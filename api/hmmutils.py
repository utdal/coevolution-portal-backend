import hashlib
import hmac
import io
import os
import pickle
import signal
import subprocess
import tempfile
from pathlib import Path

from pyhmmer.easel import Alphabet, MSAFile, SequenceFile, TextMSA
from pyhmmer.plan7 import (
    HMM,
    Background,
    Builder,
    HMMFile,
    OptimizedProfile,
    Pipeline,
    Profile,
    TopHits,
)

# Length of the HMAC-SHA256 signature that prefixes signed search hits.
_SIGNATURE_SIZE = hashlib.sha256().digest_size


def generate_hmm_and_profiles(seed_sequence_filepath: str, seed_name: str) -> tuple[Background, HMM, Profile, OptimizedProfile]:
    """
    Generate the background, the HMM, the HMM Profile, and a Pyhmmer Optimized HMM Profile from the seed sequence and name supplied.

    Parameters
    ----------
    seed_sequence_filepath : str
        Filepath of the seed sequence used to generate the HMM.
    seed_name : str
        The name of the seed supplied. Used to label the seed sequence in its aligned format.

    Returns
    -------
    tuple[pyhmmer.plan7.Background, pyhmmer.plan7.HMM, pyhmmer.plan7.Profile, pyhmmer.plan7.OptimizedProfile]
        Background, HMM, Profile, and OptimizedProfile. The background is characterized by the amino acid alphabet. The HMM and Profiles are built from pyhmmer.plan7.Builder.build_msa()
    """
    aa_alphabet = Alphabet.amino()
    seed_MSA_fname = seed_sequence_filepath
    
    with MSAFile(seed_MSA_fname, digital=False, alphabet=aa_alphabet) as msa_fs:
        loaded_seed = msa_fs.read()
        if isinstance(loaded_seed, TextMSA):
            loaded_seed_text: TextMSA = loaded_seed
        else:
            raise TypeError("The seed sequence(s) provided are not in the format of a text MSA")
        # Must convert to a digital MSA according to https://pyhmmer.readthedocs.io/en/stable/examples/msa_to_hmm.html
        loaded_seed_digital = loaded_seed_text.digitize(alphabet=aa_alphabet)
        builder = Builder(alphabet=aa_alphabet)
        background = Background(alphabet=aa_alphabet)
        loaded_seed_digital.name = f"{seed_name}_MSA".encode()
        hmm, profile, optimized_profile = builder.build_msa(loaded_seed_digital, background)
        return background, hmm, profile, optimized_profile
    raise ValueError("Invalid hmm data produced.")


def sharded_hmmsearch_from_seed(background: Background, hmm: HMM, E: float | None, T: float | None = None, database_path: str | Path | None = None, full_db_size: int = 252761752) -> TopHits:
    """
    Search an HMM against one zstd-compressed shard of the sequence database.

    E-values are computed against the size of the full database rather than the shard, so hits from all shards
    can be merged with `pyhmmer.plan7.TopHits.merge` and match a single search over the whole database.

    Parameters
    ----------
    background : pyhmmer.plan7.Background
        Background model the HMM was built with.
    hmm : pyhmmer.plan7.HMM
        Profile HMM to search with, built once from the seed sequence.
    E : float, optional
        The E-value target sequences must meet. Takes precedence over `T`.
    T : float, optional
        The bit score value target sequences must meet. See hmmsearch from Eddy's lab and search_hmm from pyhmmer.
    database_path : str or pathlib.Path
        The zstd-compressed FASTA shard (``.fasta.zst``) to search: its filepath, or an ``https://`` URL to it (e.g. a
        presigned S3 URL). A URL is downloaded with curl and decompressed as it arrives, so the shard is never stored
        whole.
    full_db_size : int
        Number of sequences in the full database across all shards. Used as ``Z`` when computing E-values.

    Returns
    -------
    pyhmmer.plan7.TopHits
        Hits found in this shard. May be empty; an empty shard is not an error.
    """
    if database_path is None:
        raise FileNotFoundError("No database path provided.")
    if str(database_path).startswith("https://"):
        # pipefail makes a failed or cut-off download fail the command, like a corrupt shard does. The timeouts turn
        # an unreachable or stalled download (under 1 KB/s for 2 minutes) into an error instead of a hang.
        command = 'set -o pipefail; curl -sSf --connect-timeout 30 --speed-limit 1024 --speed-time 120 -- "$0" | zstd -dcq > "$1"'
        source = str(database_path)
        # A presigned URL works as a credential, so it is kept out of error messages.
        label = "shard URL"
    else:
        command = 'exec zstd -dcq -- "$0" > "$1"'
        shard_path = Path(database_path)
        if not shard_path.is_file():
            raise FileNotFoundError(f"Shard not found: {shard_path}")
        source = str(shard_path)
        label = source
    aa_alphabet = Alphabet.amino()
    if E:
        pipeline = Pipeline(alphabet=aa_alphabet, background=background, E=E, Z=full_db_size)
    elif T:
        pipeline = Pipeline(alphabet=aa_alphabet, background=background, T=T, Z=full_db_size)
    else:
        pipeline = Pipeline(alphabet=aa_alphabet, background=background, Z=full_db_size)

    # search_hmm only streams from a SequenceFile opened on a real path, so zstd decompresses into a named pipe
    # (in the container's own /tmp; bind mounts may not support pipes) that Easel reads like a file.
    with tempfile.TemporaryDirectory() as tmp_dir:
        fifo_path = Path(tmp_dir, "shard.fasta")
        os.mkfifo(fifo_path)
        # The shell opens the pipe before zstd runs, so the reader below never waits on a writer that didn't start.
        # Its own process group, so curl and zstd can be killed along with the shell (a pipeline can't use exec).
        proc = subprocess.Popen(
            ["bash", "-c", command, source, str(fifo_path)],
            stderr=subprocess.PIPE,
            start_new_session=True,
        )
        try:
            try:
                with SequenceFile(str(fifo_path), format="fasta", digital=True, alphabet=aa_alphabet) as seq_file:
                    hits = pipeline.search_hmm(hmm, seq_file)
            except EOFError as exc:
                # If reading failed before any data arrived (e.g. a failed download), Easel only sees an empty file.
                # The writer has exited by then, so report its error instead.
                _, stderr = proc.communicate()
                if proc.returncode != 0:
                    raise RuntimeError(f"Reading {label} failed ({proc.returncode}): {stderr.decode().strip()}") from exc
                raise
            _, stderr = proc.communicate()
            # A corrupt or truncated shard ends the stream early without a search error, so check the exit code.
            if proc.returncode != 0:
                raise RuntimeError(f"Reading {label} failed ({proc.returncode}): {stderr.decode().strip()}")
        finally:
            if proc.poll() is None:
                os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
    return hits


def hmmsearch_from_seed(background: Background, hmm: HMM, E: float | None, T: float | None = None, database_path: str="databases/uniprot_sprot_trembl.fasta.gz") -> TopHits:
    """
    Search an HMM against a single (optionally gzip-compressed) sequence database file.

    Parameters
    ----------
    background : pyhmmer.plan7.Background
        Background model the HMM was built with.
    hmm : pyhmmer.plan7.HMM
        Profile HMM to search with, built once from the seed sequence.
    E : float, optional
        The E-value target sequences must meet. Takes precedence over `T`.
    T : float, optional
        The bit score value target sequences must meet. See hmmsearch from Eddy's lab and search_hmm from pyhmmer.
    database_path : str
        Filepath of the full sequence database that the profile is searched against.

    Returns
    -------
    pyhmmer.plan7.TopHits
        Hits found in the database. Use `hits_to_text_msa` to turn them into an MSA.
    """
    if database_path == None:
        raise FileNotFoundError("No database path provided.")
    aa_alphabet = Alphabet.amino()
    if E:
        pipeline = Pipeline(alphabet=aa_alphabet, background=background, E=E)
    elif T:
        pipeline = Pipeline(alphabet=aa_alphabet, background=background, T=T)
    else:
        pipeline = Pipeline(alphabet=aa_alphabet, background=background)
    hits = None
    with SequenceFile(database_path, digital=True, alphabet=aa_alphabet) as seq_file:
        hits = pipeline.search_hmm(hmm, seq_file)
    return hits


def hits_to_text_msa(hits: TopHits) -> TextMSA:
    """
    Convert search hits into a text MSA of the hit sequences aligned to the query HMM.

    Use this once on the final hits (after merging, for sharded searches): MSAs built separately per shard have
    different insert columns and cannot be concatenated.

    Parameters
    ----------
    hits : pyhmmer.plan7.TopHits
        Hits from `hmmsearch_from_seed`, or merged hits from `sharded_hmmsearch_from_seed`.

    Returns
    -------
    pyhmmer.easel.TextMSA
        TextMSA representation of the hits.

    Raises
    ------
    ValueError
        If there are no hits.
    TypeError
        If pyhmmer does not return a text MSA.
    """
    if not hits:
        raise ValueError("No hits found.")
    produced_msa = hits.to_msa(alphabet=hits.query.alphabet, digitize=False)
    if not isinstance(produced_msa, TextMSA):
        raise TypeError("The produced MSA is not an MSA in text format.")
    return produced_msa


def write_hmm(hmm: HMM, hmm_path: str | Path) -> None:
    """
    Write an HMM to disk so separate tasks (e.g. one per database shard) can search with the same model.

    The HMM is written in HMMER's binary format, which stores the model exactly; the text format rounds
    probabilities and could change scores of hits near the reporting threshold.

    Parameters
    ----------
    hmm : pyhmmer.plan7.HMM
        Profile HMM built from the seed sequence.
    hmm_path : str or pathlib.Path
        Filepath to write the HMM to.

    Returns
    -------
    None
    """
    with open(hmm_path, "wb") as fh:
        hmm.write(fh, binary=True)


def read_hmm(hmm_path: str | Path | bytes) -> tuple[Background, HMM]:
    """
    Read an HMM written by `write_hmm` and recreate the background model used to build it.

    Parameters
    ----------
    hmm_path : str, pathlib.Path or bytes
        Filepath of the HMM, or the file's contents (e.g. the HMM sent to the search Lambda).

    Returns
    -------
    background, hmm : tuple[pyhmmer.plan7.Background, pyhmmer.plan7.HMM]
        The default background for the HMM's alphabet (as in `generate_hmm_and_profiles`) and the HMM.
    """
    is_bytes = isinstance(hmm_path, bytes)
    with HMMFile(io.BytesIO(hmm_path) if is_bytes else hmm_path) as hmm_file:
        hmm = hmm_file.read()
    if hmm is None:
        raise ValueError("No HMM found in the bytes given." if is_bytes else f"No HMM found in {hmm_path}")
    return Background(hmm.alphabet), hmm


def dump_signed_hits(hits: TopHits, key: bytes) -> bytes:
    """
    Pickle search hits and prefix them with an HMAC-SHA256 signature, so `load_signed_hits` can check they were
    written by a holder of ``key`` (e.g. the search Lambda) before unpickling them.

    Parameters
    ----------
    hits : pyhmmer.plan7.TopHits
        Hits to serialize.
    key : bytes
        Secret signing key shared with the reader.

    Returns
    -------
    bytes
        The signature followed by the pickled hits.
    """
    data = pickle.dumps(hits)
    return hmac.new(key, data, hashlib.sha256).digest() + data


def load_signed_hits(blob: bytes, key: bytes) -> TopHits:
    """
    Check the signature on hits written by `dump_signed_hits`, then unpickle them.

    Unpickling can run code, so anything not signed with ``key`` is refused before it is unpickled.

    Parameters
    ----------
    blob : bytes
        Output of `dump_signed_hits`.
    key : bytes
        Secret signing key shared with the writer.

    Returns
    -------
    pyhmmer.plan7.TopHits
        The hits.

    Raises
    ------
    ValueError
        If the signature does not match.
    TypeError
        If the unpickled object is not a TopHits.
    """
    signature, data = blob[:_SIGNATURE_SIZE], blob[_SIGNATURE_SIZE:]
    if not hmac.compare_digest(signature, hmac.new(key, data, hashlib.sha256).digest()):
        raise ValueError("Search results failed the signature check; refusing to load them.")
    hits = pickle.loads(data)
    if not isinstance(hits, TopHits):
        raise TypeError(f"Expected TopHits, got {type(hits).__name__}.")
    return hits
