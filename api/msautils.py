import io
import re
from pathlib import Path

from dcatoolkit import MSATools
from pyhmmer.easel import Alphabet, TextMSA, TextSequence
from pyhmmer.hmmer import hmmalign
from pyhmmer.plan7 import HMMFile


def align_sequences_with_hmm(sequences: list[str] | str | io.IOBase, 
                             hmm: str | io.BytesIO, 
                             headers: str | list[str] | None = None) -> dict:
    """

    Sequences are aligned to profile hmm. Sequences may be formatted in multiple ways, but if
    provided as str or list of strings, headers may be provided. If sequences are provided as a fasta,
    headers from the file are used.

    Parameters
    ----------
    sequences - can be string, list of strings, or fasta file
    hmm - can be file path/name or file object
    headers - Optional: can be string or list of strings describing the sequences provided. Only used if
              sequences are provided as a string or list of strings. Otherwise, the headers from the fasta 
              are used

    Returns
    -------
    Dictionary where keys are headers and values are aligned sequences.

    """
    parsed_sequences = None

    with HMMFile(hmm) as hmm_file:
        hmm = hmm_file.read()
    
    if not isinstance(sequences, list):
        # Check to see if FASTA
        if isinstance(sequences, str):
            sequences = sequences.split()
        elif isinstance(sequences, io.StringIO):
            sequences = sequences.getvalue().split()
        else:
            headers_from_MSA, sequences_from_MSA = zip(*MSATools.load_from_file(sequences).MSA)
            headers = list(headers_from_MSA)
            sequences = list(sequences_from_MSA)

    if isinstance(sequences, list) and len(sequences) > 0:
        parsed_sequences = []
        for count, sequence in enumerate(sequences):
            if headers:
                parsed_sequences.append(TextSequence(name=headers.pop(0).encode(), sequence=sequence).digitize(Alphabet.amino()))
            else:
                parsed_sequences.append(TextSequence(name=f"Sequence {str(count+1)}".encode(), sequence=sequence).digitize(Alphabet.amino()))    
        
    if hmm is not None and parsed_sequences is not None:
        aligned_sequences = hmmalign(hmm, parsed_sequences, trim=True)

        if isinstance(aligned_sequences, TextMSA):
            return format_aligned_seqs(aligned_sequences)
        else:
            raise ValueError("Aligned sequences are not a TextMSA")
    else:
        raise ValueError("HMM, Original MSA, or sequences not loaded correctly or missing.")


def format_aligned_seqs(aligned_obj):
    """

    Formats aligned sequence object into a dictionary where keys are the headers and sequences
    are the values. If the sequence has been aligned, all . and lower chars are removed

    Parameters
    ----------
    aligned_obj - pyhmmer.easel.TextMSA object 

    Returns
    -------
    Dictionary where keys are headers and values are aligned sequences.

    """
    formatted = {}
    for idx, item in enumerate(aligned_obj.names):
        seq = re.sub(r"[a-z.]", "", aligned_obj.alignment[idx])
        formatted[item.replace(">","")] = seq
    return formatted


def combine_easel_TextMSA(text_msa1: TextMSA, text_msa2: TextMSA):
    
    all_sequence_names: list[str] = []
    all_sequence_alignments = []
    for text_sequence in text_msa1.sequences:
        all_sequence_names.append(text_sequence.name)
    for text_sequence in text_msa2.sequences:
        all_sequence_names.append(text_sequence.name)
    all_sequence_alignments = text_msa1.alignment + text_msa2.alignment

    for name, sequence in zip(all_sequence_names, all_sequence_alignments):
        print(f">{name}")
        print(sequence)


def filter_by_consecutive_gaps(input_source: str | io.IOBase, output_source: str | Path | io.TextIOBase, perc_max_gaps: int | None, max_seqs: int) -> None:
    """
    Filters specified input source by the number of maximum continuous gaps supplied and writes to output source.

    Parameters
    ----------
    input_source : str or io.IOBase
        Filepath (if str) where the MSA to be filtered is located. If the input source is a IOBase object, then it will be considered the MSA.
    output_source : str or io.IOBase
        Output filepath to write the filtered MSA to. If the output source is an IOBase object, then the MSA will be written to the IOBase object.
    perc_max_gaps : int, optional
        Maximum run of continuous gaps allowed in a sequence, as a percentage of the number of residues in the first sequence of the MSA. If None or 0, it will not filter based off of any maximum number of continuous gaps, but will clean the afa.
    max_seqs : int
        Maximum number of sequences kept in the output MSA. Sequences beyond this count, after gap filtering, are dropped in their existing order.

    Returns
    -------
    None
    """
    input_MSA = MSATools.load_from_file(input_source)
    input_MSA_cols = sum(c.isalpha() for c in input_MSA.MSA[0][1])
    if perc_max_gaps:
        max_gaps = int((perc_max_gaps / 100) * input_MSA_cols)
    else:
        max_gaps = None
    output_MSA = MSATools(input_MSA.filter_by_continuous_gaps(max_gaps))
    output_MSA = MSATools(output_MSA.MSA[:max_seqs])
    output_MSA.write(output_source)


def get_msa_stats(msa_path: str) -> tuple[int, int]:
    """
    Get the number of rows and columns from an MSA loaded from the supplied MSA filepath.

    Parameters
    ----------
    msa_path:
        Filepath of Multiple Sequence Alignment.

    Returns
    -------
    rows, cols : tuple[int, int]
        Number of rows and number of columns in the MSA.
    """
    msa = MSATools.load_from_file(msa_path)
    rows = len(msa)
    cols = len(msa.MSA[0][1])
    return rows, cols


def get_first_sequence(msa_path: str) -> tuple[str, str]:
    """
    Get the name and aligned sequence (gaps kept) of the first sequence in an MSA or FASTA file.

    Parameters
    ----------
    msa_path : str
        Filepath of Multiple Sequence Alignment or single-sequence FASTA.

    Returns
    -------
    name, aligned_sequence : tuple[str, str]
        Name from the first header and the first sequence as it appears in the alignment.
    """
    msa = MSATools.load_from_file(msa_path)
    header, aligned_sequence = msa.MSA[0]
    name = header.lstrip(">").split()[0]
    return name, aligned_sequence
