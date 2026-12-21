import base64
import functools
import json
import logging
import threading
from pathlib import Path, PurePosixPath

import boto3
import botocore.exceptions
import pyhmmer
from botocore.config import Config
from django.conf import settings
from pyhmmer.plan7 import TopHits

from .hmmutils import load_signed_hits

logger = logging.getLogger(__name__)

# Creating boto3 clients isn't thread-safe (using them is), and the search worker runs shards in threads.
_client_lock = threading.Lock()


class LambdaUnavailable(Exception):
    """The search Lambda was throttled or couldn't be reached, so no search started; safe to retry."""


@functools.cache
def _s3_client():
    with _client_lock:
        return boto3.client("s3", region_name=settings.AWS_REGION)


@functools.cache
def _lambda_client():
    # Waits just over the Lambda's own 900 s limit, and never retries by itself: a retry could start a second
    # search of the same shard, so retries are left to search_shard. Keepalive stops network devices from dropping
    # the connection while it sits silent during a long search.
    with _client_lock:
        return boto3.client("lambda", region_name=settings.AWS_REGION, config=Config(
            read_timeout=910,
            connect_timeout=10,
            retries={"max_attempts": 0},
            tcp_keepalive=True,
        ))


def list_s3_shards() -> list[str]:
    """
    List the database shards in S3, matched like the local shard folder.

    Returns
    -------
    list of str
        Sorted keys under SEARCH_S3_SHARD_PREFIX whose file names match HMM_DATABASE_SHARD_PATTERN.
    """
    pages = _s3_client().get_paginator("list_objects_v2").paginate(
        Bucket=settings.SEARCH_S3_BUCKET, Prefix=settings.SEARCH_S3_SHARD_PREFIX
    )
    return sorted(
        obj["Key"] for page in pages for obj in page.get("Contents", [])
        if PurePosixPath(obj["Key"]).match(settings.HMM_DATABASE_SHARD_PATTERN)
    )


def search_shard_with_lambda(hmm_path: str | Path, shard_key: str, E: float | None, Z: int) -> TopHits:
    """
    Search one S3 shard with the search Lambda, then download, verify and return its hits.

    Parameters
    ----------
    hmm_path : str or pathlib.Path
        The run's query HMM, written by `write_hmm`. Its folder is named after the original task.
    shard_key : str
        S3 key of the shard, from `list_s3_shards`.
    E : float, optional
        The E-value target sequences must meet.
    Z : int
        Number of sequences in the full database, used for E-values.

    Returns
    -------
    pyhmmer.plan7.TopHits
        The shard's hits.

    Raises
    ------
    LambdaUnavailable
        If the Lambda was throttled or couldn't be reached.
    RuntimeError
        If the search failed in the Lambda, or the Lambda runs a different pyhmmer version.
    ValueError
        If the result fails the signature check.
    """
    task_id = Path(hmm_path).parent.name
    shard_name = PurePosixPath(shard_key).name
    result_key = f"{settings.SEARCH_S3_RUNS_PREFIX}{task_id}/{shard_name}.hits"
    payload = {
        "task_id": task_id,
        "hmm": base64.b64encode(Path(hmm_path).read_bytes()).decode(),
        "bucket": settings.SEARCH_S3_BUCKET,
        "shard_key": shard_key,
        "result_key": result_key,
        "E": E,
        "Z": Z,
    }
    try:
        response = _lambda_client().invoke(FunctionName=settings.SEARCH_LAMBDA_FUNCTION, Payload=json.dumps(payload))
    except botocore.exceptions.ClientError as exc:
        if exc.response["Error"]["Code"] == "TooManyRequestsException":
            raise LambdaUnavailable(f"Search Lambda throttled on {shard_name}") from exc
        raise
    except botocore.exceptions.ConnectionError as exc:
        raise LambdaUnavailable(f"Couldn't reach the search Lambda for {shard_name}: {exc}") from exc

    # The Lambda's request id finds this run in its CloudWatch logs; the Lambda logs task_id for the reverse.
    request_id = response["ResponseMetadata"]["RequestId"]
    reply = response["Payload"].read().decode()
    # A search that raised or timed out still returns normally; boto3 only marks it with FunctionError.
    if "FunctionError" in response:
        raise RuntimeError(f"Search Lambda failed on {shard_name} (request {request_id}): {reply[:1000]}")
    logger.info("Task %s: %s searched by Lambda request %s", task_id, shard_name, request_id)

    # Hits are pickled, and pickles don't reliably load across pyhmmer versions.
    lambda_version = json.loads(reply).get("pyhmmer_version")
    if lambda_version != pyhmmer.__version__:
        raise RuntimeError(
            f"Search Lambda runs pyhmmer {lambda_version}, this server {pyhmmer.__version__}; rebuild whichever is behind."
        )

    s3 = _s3_client()
    blob = s3.get_object(Bucket=settings.SEARCH_S3_BUCKET, Key=result_key)["Body"].read()
    s3.delete_object(Bucket=settings.SEARCH_S3_BUCKET, Key=result_key)
    return load_signed_hits(blob, settings.SEARCH_RESULT_HMAC_KEY.encode())
