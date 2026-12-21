import io
import json
import os
import pickle
import shutil
import tempfile
from pathlib import Path

import numpy as np
from celery import chord, shared_task, states
from celery.utils.log import get_task_logger
from dca import dca_class
from dcatoolkit import StructureInformation
from django.conf import settings
from django.core.files import File
from django.core.files.base import ContentFile
from django.db import OperationalError
from django.utils import timezone
from rest_framework.exceptions import ValidationError

from .awsutils import LambdaUnavailable, list_s3_shards, search_shard_with_lambda
from .hmmutils import (
    generate_hmm_and_profiles,
    hits_to_text_msa,
    hmmsearch_from_seed,
    read_hmm,
    sharded_hmmsearch_from_seed,
    write_hmm,
)
from .mappingutils import get_mapped_residues
from .models import (
    PDB,
    APIDataObject,
    APITaskMeta,
    CeleryTaskMeta,
    DirectCouplingAnalysis,
    EvolutionSimulation,
    MappedDi,
    MultipleSequenceAlignment,
    SeedSequence,
    StructureContacts,
)
from .msautils import (
    filter_by_consecutive_gaps,
    get_first_sequence,
    get_msa_stats,
)
from .SEEC.seec import SEECnt
from .taskutils import APITaskBase

logger = get_task_logger(__name__)


@shared_task(base=APITaskBase, bind=True)
def generate_msa_task(self, seed, msa_name=None, E=None, perc_max_gaps=None):
    self.set_progress(message="Starting...", percent=0)
    if msa_name is None:
        msa_name = self.get_task_id()

    header, *sequence_lines = seed.splitlines()
    sequence = "".join(sequence_lines)

    f = ContentFile(f"{header}\n{sequence}\n", name=msa_name)
    seedObj = SeedSequence.objects.create(
        name=msa_name, fasta=f
    )

    self.set_progress(message="Doing HMM search...", percent=10)

    background, hmm, _, _ = generate_hmm_and_profiles(seed_sequence_filepath=seedObj.fasta.path, seed_name=msa_name)
    
    if settings.HMM_SEARCH_BACKEND in ("chord", "lambda"):
        if settings.HMM_SEARCH_BACKEND == "chord":
            shard_source = settings.HMM_DATABASE_SHARDS
            shard_paths = sorted(
                str(path) for path in Path(settings.HMM_DATABASE_SHARDS).glob(settings.HMM_DATABASE_SHARD_PATTERN)
            )
        else:
            # S3 keys instead of filepaths.
            shard_source = f"s3://{settings.SEARCH_S3_BUCKET}/{settings.SEARCH_S3_SHARD_PREFIX}"
            shard_paths = list_s3_shards()
        if not shard_paths:
            raise FileNotFoundError(f"No shards matching {settings.HMM_DATABASE_SHARD_PATTERN} in {shard_source}")
        hmm_path = _prepare_search_dir(self.get_task_id(), hmm)
        work_dir = str(hmm_path.parent)
        self.set_progress(message=f"Searching {len(shard_paths)} database shards...", percent=5)
        # The chord's merge step takes over this task's id, so the MSA keeps the id DCA and mapping wait on.
        raise self.replace(chord(
            [
                search_shard.s(
                    str(hmm_path), shard_path, E, settings.HMM_DATABASE_Z, self.get_task_id(), len(shard_paths)
                )
                for shard_path in shard_paths
            ],
            merge_msa_shards.s(work_dir, str(seedObj.id), msa_name, perc_max_gaps).on_error(
                msa_search_failed.s(work_dir)
            ),
        ))

    hits = hmmsearch_from_seed(background=background, hmm=hmm, database_path=settings.HMM_DATABASE, E=E)
    preprocessed_msa = hits_to_text_msa(hits)

    _save_msa(self, seedObj, preprocessed_msa, msa_name, perc_max_gaps)


def _save_msa(task, seed_obj, text_msa, msa_name, perc_max_gaps, percent=90):
    """Filter the searched MSA and save it as the MSA object with the task's id (shared by both search paths)."""
    task.set_progress(message="Filtering!", percent=percent)

    msa = MultipleSequenceAlignment.objects.create(
        id=task.get_task_id(),
        user=task.get_user(),
        expires=timezone.now() + settings.DATA_EXPIRATION,
        seed=seed_obj,
        fasta=ContentFile("", msa_name)
    )

    preprocessed_file = io.BytesIO()
    text_msa.write(preprocessed_file, "afa")
    filter_by_consecutive_gaps(preprocessed_file, msa.fasta.path, perc_max_gaps, 50000)

    msa.quality = MultipleSequenceAlignment.Qualities.GOOD
    rows, cols = get_msa_stats(msa.fasta.path) 
    msa.depth = rows
    msa.cols = cols
    msa.save()

    task.set_progress(message="", percent=100)


def _prepare_search_dir(task_id, hmm):
    """Create the working folder for one sharded search and write its query HMM. Returns the HMM path."""
    work_dir = Path(settings.MEDIA_ROOT, "tmp", "msa_search", str(task_id))
    work_dir.mkdir(parents=True, exist_ok=True)
    hmm_path = work_dir / "query.hmm"
    write_hmm(hmm, hmm_path)
    return hmm_path


# time_limit kills a stuck shard (e.g. a hung pipe) so the chord fails instead of waiting forever. It must stay
# below the broker's visibility_timeout (7200 s), or Redis would re-deliver a shard that is still running.
# Those limits only apply to processes (chord mode); in lambda mode the Lambda's own 900 s limit applies. Throttled or
# unreachable Lambdas are retried with growing delays (up to 5 minutes apart), since no search started.
@shared_task(acks_late=True, reject_on_worker_lost=True, soft_time_limit=3300, time_limit=3600,
             autoretry_for=(LambdaUnavailable,), retry_backoff=True, retry_backoff_max=300, max_retries=10)
def search_shard(hmm_path, shard_path, E=None, Z=None, parent_task_id=None, n_shards=None):
    """
    Search one database shard with the HMM at ``hmm_path`` and pickle the TopHits next to it.

    ``shard_path`` is a local filepath, or an S3 key when HMM_SEARCH_BACKEND is "lambda" (the search Lambda then
    searches it). If ``parent_task_id`` and ``n_shards`` are given, updates the original task's progress bar.
    Returns the path of the pickled hits for the merge step.
    """
    Z = Z if Z is not None else settings.HMM_DATABASE_Z
    if settings.HMM_SEARCH_BACKEND == "lambda":
        hits = search_shard_with_lambda(hmm_path, shard_path, E, Z)
    else:
        background, hmm = read_hmm(hmm_path)
        hits = sharded_hmmsearch_from_seed(
            background=background,
            hmm=hmm,
            E=E,
            database_path=Path(shard_path),
            full_db_size=Z,
        )
    hits_path = Path(hmm_path).parent / f"{Path(shard_path).name}.hits.pkl"
    # Write under a temporary name and rename, so a crash never leaves a half-written results file.
    tmp_path = hits_path.with_name(hits_path.name + ".tmp")
    with open(tmp_path, "wb") as fh:
        pickle.dump(hits, fh)
    os.replace(tmp_path, hits_path)

    if parent_task_id is not None and n_shards:
        _report_shard_progress(hits_path.parent, parent_task_id, n_shards)
    return str(hits_path)


def _report_shard_progress(work_dir, parent_task_id, n_shards):
    """Set the original task's progress from the number of finished shards (5% at the start, 90% when all are done)."""
    finished = len(list(Path(work_dir).glob("*.hits.pkl")))
    percent = round(5 + 85 * finished / n_shards)
    # Only move forward: two shards finishing together can't make the bar go back.
    try:
        CeleryTaskMeta.objects.filter(id=parent_task_id, percent__lt=percent).update(
            percent=percent,
            message=f"Searched {finished} of {n_shards} shards",
        )
    except OperationalError as exc:
        # Progress is cosmetic, so a busy database mustn't fail a shard whose hits are saved. The next shard's
        # update counts this one's file too, so the bar catches up.
        logger.warning("Skipped progress update for task %s: %s", parent_task_id, exc)


@shared_task(base=APITaskBase, bind=True)
def merge_msa_shards(self, hits_paths, work_dir, seed_id, msa_name, perc_max_gaps):
    """
    Chord callback: merge every shard's hits into one MSA and save it.

    Runs with the id of the original generate_msa_task (it replaced itself with the chord), so APITaskBase records
    success or failure on the task DCA and mapping are waiting on.
    """
    try:
        self.set_progress(message=f"Merging hits from {len(hits_paths)} shards...", percent=90)
        all_hits = []
        for hits_path in hits_paths:
            with open(hits_path, "rb") as fh:
                all_hits.append(pickle.load(fh))
        hits = all_hits[0].merge(*all_hits[1:])
        if hits.searched_sequences != settings.HMM_DATABASE_Z:
            logger.warning(
                "Searched %d sequences but HMM_DATABASE_Z is %d; E-values may be off.",
                hits.searched_sequences, settings.HMM_DATABASE_Z,
            )
        text_msa = hits_to_text_msa(hits)
        seed_obj = SeedSequence.objects.get(id=seed_id)
        _save_msa(self, seed_obj, text_msa, msa_name, perc_max_gaps, percent=95)
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)


@shared_task
def msa_search_failed(request, exc, traceback, work_dir):
    """
    Chord error callback: a shard failed, so the merge never runs. Mark the original task failed (``request.id`` is
    its id) so DCA and mapping stop waiting, and remove the run's working folder.
    """
    CeleryTaskMeta.objects.filter(id=request.id).update(
        state=states.FAILURE,
        successful=False,
        time_ended=timezone.now(),
        message=f"MSA search failed: {exc}"[:255],
    )
    shutil.rmtree(work_dir, ignore_errors=True)


@shared_task(base=APITaskBase, bind=True, max_retries=None)
def compute_dca_task(self, msa_id, theta=None, wait=True):
    prev_task = CeleryTaskMeta.objects.filter(id=msa_id)
    if prev_task.exists() and wait:
        pt = prev_task.first()
        if not pt.successful:
            if pt.state == "FAILURE":
                raise Exception("Previous task failed")
            self.set_progress(message="Waiting for MSA", percent=0)
            raise self.retry(countdown=60)

    msa = MultipleSequenceAlignment.objects.get(id=msa_id)

    self.set_progress(message="Running DCA", percent=10)
    protein_family = dca_class.dca(msa.fasta.path)

    if theta:
        protein_family.mean_field(theta=theta)
    else:
        protein_family.mean_field()

    dca = DirectCouplingAnalysis.objects.create(
        id=self.get_task_id(),
        user=self.get_user(),
        expires=timezone.now() + settings.DATA_EXPIRATION,
        msa=msa
    )

    # Limit to top 5000
    di = protein_family.DI
    di = di[di[:, 2].argsort()[::-1]]
    di[:, 0] = di[:, 0] + 1
    di[:, 1] = di[:, 1] + 1
    di = di[:5000]

    # Not currently used, takes a lot of space
    # dca.e_ij = protein_family.couplings
    # dca.h_i = protein_family.localfields
    dca.m_eff = protein_family.Meff
    dca.ranked_di = di
    dca.save()
    self.set_progress(message="", percent=100)


@shared_task(base=APITaskBase, bind=True, max_retries=None)
def map_residues_task(self, dca_id, pdb_id, chain1, chain2, auth_chain_id_supplied, auth_residue_id_supplied, wait=True):
    prev_task = CeleryTaskMeta.objects.filter(id=dca_id)
    if prev_task.exists() and wait:
        pt = prev_task.first()
        if not pt.successful:
            if pt.state == "FAILURE":
                raise Exception("Previous task failed")
            self.set_progress(message="Waiting for DCA", percent=0)
            raise self.retry(countdown=60)

    dca = DirectCouplingAnalysis.objects.get(id=dca_id)
    if dca.msa.seed:
        seed = dca.msa.seed
    else:
        # Uploaded MSA: use its first sequence (gaps kept) as the seed. An HMM built from the
        # whole MSA drops majority-gap columns and shifts the mapping.
        seed_name, aligned_seed = get_first_sequence(dca.msa.fasta.path)
        seed = SeedSequence.objects.create(
            name=seed_name[:200],
            fasta=ContentFile(f">{seed_name}\n{aligned_seed}\n", name=seed_name)
        )

    self.set_progress(message="Mapping residues", percent=10)
    if len(pdb_id) <= 8:
        structure_information = StructureInformation.fetch_pdb(pdb_id, 'mmcif')
        protein_sequence_1 = structure_information.get_non_missing_sequence(chain1, auth_chain_id_supplied)
        protein_sequence_2 = structure_information.get_non_missing_sequence(chain2, auth_chain_id_supplied)
        valid_residues_1 = structure_information.get_valid_chain_residues(chain_id=chain1, auth_seq_id=auth_residue_id_supplied, auth_chain_id_supplied=auth_chain_id_supplied)
        valid_residues_2 = structure_information.get_valid_chain_residues(chain_id=chain2, auth_seq_id=auth_residue_id_supplied, auth_chain_id_supplied=auth_chain_id_supplied)
    else:
        pdb_model = PDB.objects.get(id=pdb_id)
        
        if pdb_model.file_type == 'cif':
            structure_information = StructureInformation.read_mmCIF_file(pdb_model.pdb_file.path)
            protein_sequence_1 = structure_information.get_non_missing_sequence(chain1, auth_chain_id_supplied)
            protein_sequence_2 = structure_information.get_non_missing_sequence(chain2, auth_chain_id_supplied)
            valid_residues_1 = structure_information.get_valid_chain_residues(chain_id=chain1, auth_seq_id=auth_residue_id_supplied, auth_chain_id_supplied=auth_chain_id_supplied)
            valid_residues_2 = structure_information.get_valid_chain_residues(chain_id=chain2, auth_seq_id=auth_residue_id_supplied, auth_chain_id_supplied=auth_chain_id_supplied)
        elif pdb_model.file_type == 'pdb':
            structure_information = StructureInformation.read_pdb_file(pdb_model.pdb_file.path)
            protein_sequence_1 = structure_information.get_non_missing_sequence(chain1)
            protein_sequence_2 = structure_information.get_non_missing_sequence(chain2)
            valid_residues_1 = structure_information.get_valid_chain_residues(chain_id=chain1)
            valid_residues_2 = structure_information.get_valid_chain_residues(chain_id=chain2)

    mapped_di = get_mapped_residues(
        dca.ranked_di, seed.name, seed.fasta.path, pdb_id, protein_sequence_1, protein_sequence_2, valid_residues_1, valid_residues_2
    )

    MappedDi.objects.create(
        id=self.get_task_id(),
        protein_name=pdb_id,
        seed=seed,
        dca=dca,
        mapped_di=mapped_di,
    )
    self.set_progress(message="", percent=100)


@shared_task(base=APITaskBase, bind=True)
def generate_contacts_task(
    self, pdb_id: str, ca_only: bool = False, threshold: float = 8, is_cif: bool = True, auth_chain_id_supplied:bool = False, auth_residue_id_supplied: bool = False
):
    self.set_progress(message="Generating contacts", percent=0)

    contacts_dict = {}
    if is_cif:
        structure_info = StructureInformation.fetch_pdb(pdb_id, 'mmcif')
        
        if auth_chain_id_supplied:
            unique_chains = np.array(list(structure_info.auth_chain_dict.keys()))
        else:
            unique_chains = structure_info.unique_chains
            
        for chain_id_1 in unique_chains:
            for chain_id_2 in unique_chains:
                if auth_chain_id_supplied:
                    contacts_name = f"{structure_info.auth_chain_dict[chain_id_1]} [auth {chain_id_1}], {structure_info.auth_chain_dict[chain_id_2]} [auth {chain_id_2}]"
                else:
                    contacts_name = f"{chain_id_1} [auth {structure_info.chain_auth_dict[chain_id_1]}], {chain_id_2} [auth {structure_info.chain_auth_dict[chain_id_2]}]"
                contacts = structure_info.get_contacts(
                    ca_only, threshold, chain_id_1, chain_id_2, auth_chain_id_supplied=auth_chain_id_supplied, auth_seq_id=auth_residue_id_supplied
                )
                contacts = [(int(a), int(b)) for a, b in contacts] # sets and np ints not JSON serializable
                contacts_dict[contacts_name] = contacts
    else:
        structure_info = StructureInformation.fetch_pdb(pdb_id, 'pdb')
        unique_chains = structure_info.unique_chains
        for chain_id_1 in unique_chains:
            for chain_id_2 in unique_chains:
                contacts_name = f"{chain_id_1}, {chain_id_2}"
                contacts = structure_info.get_contacts(
                    ca_only, threshold, chain_id_1, chain_id_2
                )
                contacts = [(int(a), int(b)) for a, b in contacts] # sets and np ints not JSON serializable
                contacts_dict[contacts_name] = contacts
    
    
            
    StructureContacts.objects.create(
        id=self.get_task_id(),
        pdb_id=pdb_id,
        ca_only=ca_only,
        threshold=threshold,
        contacts=contacts_dict,
    )
    self.set_progress(message="", percent=100)


@shared_task
def cleanup_expired_data():
    old_tasks = APITaskMeta.objects.filter(expires__lte=timezone.now())
    old_data = APIDataObject.objects.filter(expires__lte=timezone.now())

    if len(old_tasks) or len(old_data):
        print(f"{len(old_tasks)} tasks and {len(old_data)} objects have expired.")

        if settings.DELETE_EXPIRED_DATA:
            print("Deleting...")
            old_tasks.delete()
            old_data.delete()

@shared_task(base=APITaskBase, bind=True, max_retries=None)
def run_evolution_simulation(self, msa_id, nt_sequence, temperature, steps):
    """Run SEEC simulation.

    We accept ``msa_id`` instead of a file path so that the evolution
    simulation can be started immediately after the *generate-msa* task is
    queued.  The worker will poll the database until the corresponding
    ``MultipleSequenceAlignment`` row (created by ``generate_msa_task``)
    appears and then proceed.
    """

    sim_instance = None
    try:
        sim_instance = EvolutionSimulation.objects.filter(task_id=self.request.id).first()

        task_meta = CeleryTaskMeta.objects.filter(id=msa_id).first()
        msa_obj = MultipleSequenceAlignment.objects.filter(id=msa_id).first()
        
        if msa_obj is None:
            if task_meta:
                task_meta.refresh_from_db()
                if task_meta.state == states.FAILURE:
                    message = task_meta.message or "MSA generation task failed"
                    raise ValidationError(message)
                self.set_progress(message="Waiting for MSA", percent=0)
                raise self.retry(countdown=60)
            else:
                # No Celery task exists for this msa_id and the record is absent.
                raise ValidationError("No saved MSA exists for the supplied id.")

        msa_path = msa_obj.fasta.path

        seec = SEECnt(msa=msa_path)
        self.set_progress(message="Running SEEC", percent=30)
        if sim_instance:
            sim_instance.percent = 30
            sim_instance.save(update_fields=["percent"])

        result = seec.resultsAPI(
            input_NTSeq=nt_sequence,
            num_steps=steps,
            selection_temp=temperature,
        )

        self.set_progress(message="Saving results", percent=90)
        if sim_instance:
            sim_instance.percent = 90
            sim_instance.save(update_fields=["percent"])

        output_data = [
            {
                "aminoacids": result[0],
                "steps": result[2],
                "hamiltonians": result[1],
            }
        ]

        with tempfile.NamedTemporaryFile(mode="w+", delete=False, suffix=".json") as out_json:
            json.dump(output_data, out_json)
            out_json_path = out_json.name

        if sim_instance:
            with open(out_json_path, "rb") as f:
                sim_instance.result_file.save(
                    f"result_{sim_instance.id}.json", File(f), save=True
                )
            sim_instance.completed = True
            sim_instance.percent = 100
            sim_instance.save()

        self.set_progress(message="", percent=100)
        return {"json_file": out_json_path}

    except Exception as e:
        import traceback

        self.update_state(
            state=states.FAILURE,
            meta={
                "exc_type": type(e).__name__,
                "exc_message": str(e),
                "traceback": traceback.format_exc(),
            },
        )

        if sim_instance:
            sim_instance.error_message = str(e)
            sim_instance.completed = False
            sim_instance.save(update_fields=["error_message", "completed"])

        raise
