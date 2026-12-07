import numpy as np
import numpy.typing as npt
from dcatoolkit import DirectInformationData, ResidueAlignment
from pyhmmer.easel import Alphabet, TextSequence
from pyhmmer.hmmer import hmmscan

from .hmmutils import generate_hmm_and_profiles
from .msautils import get_first_sequence


def produce_alignment_to_protein(seed_name: str, seed_sequence_filepath: str, protein_name: str, protein_sequence: str, valid_residues: list[tuple[int, str]]) -> ResidueAlignment:
    """
    Produces a ResidueAlignment object that represents the alignment between the MSA generated from an HMM and a specified target protein sequence.

    Parameters
    ----------
    protein_sequence : str
        Sequence of protein to align pairs to.
    seed_sequence_filepath : str
        Filepath of the seed sequence used to generate the HMM & Profiles needed to produce the MSA.
    seed_name : str
        The name of the seed supplied. Used to label the domain portion of the alignment.
    protein_name : str
        The name of the protein supplied. Used to label the target portion of the alignment.

    Returns
    -------
    dcatoolkit.analytics.ResidueAlignment
        ResidueAlignment object generated from input of parameters returned from hmmscan with the same HMM used to produce the MSA and the target's protein sequence.
    """
    aa_alphabet = Alphabet.amino()
    background, hmm, _profile, _optimized_profile = generate_hmm_and_profiles(seed_sequence_filepath, seed_name)
    protein_query = TextSequence(name=f"{protein_name}".encode(), sequence=protein_sequence).digitize(alphabet=aa_alphabet)
    hits = list(hmmscan(queries=protein_query, profiles=[hmm], background=background))
    # Queries refers to the protein sequence, which yields the target of the alignment.
    # Profiles refers to the domain's profile HMM generated from the domain / full protein's seed sequence. The same HMM used to generate an MSA.
    best_alignment = hits[0][0].best_domain.alignment

    def _to_str(value):
        return value.decode() if isinstance(value, bytes) else value

    return ResidueAlignment(_to_str(best_alignment.hmm_name), _to_str(best_alignment.target_name), best_alignment.hmm_from, best_alignment.target_from, best_alignment.hmm_sequence, best_alignment.target_sequence, valid_residues=valid_residues)


def get_mapped_residues(DI_arr: npt.NDArray, seed_name: str, seed_sequence_filepath: str, protein_name: str, protein_sequence_1: str, protein_sequence_2: str, valid_residues_1: list[tuple[int, str]], valid_residues_2: list[tuple[int, str]], pairs_only: bool=False) -> npt.NDArray:
    """
    Get the residues supplied mapped to the protein structure indexed at the RCSB PDB id supplied. The elements of pairs are mapped to chain1 and chain2 supplied respectively.

    Parameters
    ----------
    DI_arr : numpy.ndarray
        Array of DI pairs and their values represented as a 3-column ndarray.
    rcsb_pdb_id : str
        The PDB ID of the protein structure of interest that will be fetched from RCSB.
    seed_name : str
        The name of the seed supplied. Used to label the domain portion of the alignment.
    seed_sequence_filepath : str
        Filepath of the single seed sequence used to generate the HMM & Profiles needed to produce the MSA. It may be an aligned row from the MSA (with gaps); DI indices are MSA columns, so they are converted to positions in the ungapped seed, and pairs on the seed's gap columns are dropped.
    protein_name : str
        The name of the protein supplied. Used to label the target portion of the alignment.
    protein_sequence_1 : str
        Sequence of the protein or chain that the first column of your DI array maps to.
    protein_sequence_2 : str
        Sequence of the protein or chain that the second column of your DI array maps to.
    protein_offset_1 : int
        Residue index where the first protein sequence starts.
    protein_offset_2 : int
        Residue index where the second protein sequence starts.
    pairs_only : bool
        True if we should drop the 3rd, DI, column.
    
    
    Returns
    -------
    mapped_residues : numpy.ndarray
        The residues corresponding to the MSA generated from the HMM profile mapped to the structure supplied.
    """
    # A gapped seed (an aligned MSA row) needs its DI columns converted: the HMM built from it
    # drops the gap columns, so alignment positions are ungapped seed positions.
    _, aligned_seed = get_first_sequence(seed_sequence_filepath)
    if not aligned_seed.isalpha():
        column_to_position = get_column_to_position(aligned_seed)
        DI_arr = np.array([
            (column_to_position[int(i)], column_to_position[int(j)], di)
            for i, j, di in DI_arr
            if int(i) in column_to_position and int(j) in column_to_position
        ])
    res_align_1 = produce_alignment_to_protein(protein_sequence=protein_sequence_1, seed_sequence_filepath=seed_sequence_filepath, seed_name=seed_name, protein_name=protein_name, valid_residues=valid_residues_1)
    res_align_2 = produce_alignment_to_protein(protein_sequence=protein_sequence_2, seed_sequence_filepath=seed_sequence_filepath, seed_name=seed_name, protein_name=protein_name, valid_residues=valid_residues_2)
    DI_data = DirectInformationData.load_as_ndarray(DI_arr)
    mapped_residues = DI_data.get_ranked_mapped_pairs(res_align_1, res_align_2, pairs_only=pairs_only)
    return mapped_residues


def get_column_to_position(aligned_sequence: str) -> dict[int, int]:
    """
    Map MSA columns to residue positions in an aligned sequence.

    Parameters
    ----------
    aligned_sequence : str
        Sequence as it appears in an alignment, possibly containing gaps.

    Returns
    -------
    dict of {int : int}
        1-indexed MSA column to 1-indexed position in the ungapped sequence. Columns where the sequence has a gap are absent.
    """
    column_to_position = {}
    position = 0
    for column, residue in enumerate(aligned_sequence, start=1):
        if residue.isalpha():
            position += 1
            column_to_position[column] = position
    return column_to_position
