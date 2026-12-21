"""
Entry point of the search Lambda (built with Dockerfile.lambda): searches one database shard per request.

Called by `api.awsutils.search_shard_with_lambda`, which documents the request. Imports only `api.hmmutils`,
pyhmmer and boto3; Django isn't in the image.
"""
import base64
import logging
import os

import boto3
import pyhmmer

from api.hmmutils import dump_signed_hits, read_hmm, sharded_hmmsearch_from_seed

logger = logging.getLogger()
logger.setLevel(logging.INFO)

# Created once per Lambda container and reused by its later requests. The region comes from Lambda's environment.
s3 = boto3.client("s3")


def handler(event, context):
    """
    Search one S3 shard and write its signed hits to S3.

    Parameters
    ----------
    event : dict
        ``task_id`` (for the logs), ``hmm`` (the query HMM file, base64), ``bucket``, ``shard_key``, ``result_key``,
        ``E`` and ``Z`` (see `sharded_hmmsearch_from_seed`).
    context : LambdaContext
        Unused.

    Returns
    -------
    dict
        ``pyhmmer_version`` (checked by the caller, since results are pickled), and the hit and sequence counts.
    """
    logger.info("Task %s: searching %s", event["task_id"], event["shard_key"])
    background, hmm = read_hmm(base64.b64decode(event["hmm"]))
    # The Lambda's role can read the shards, so it signs the link curl streams this one from.
    url = s3.generate_presigned_url(
        "get_object", Params={"Bucket": event["bucket"], "Key": event["shard_key"]}, ExpiresIn=3600
    )
    hits = sharded_hmmsearch_from_seed(background, hmm, E=event["E"], database_path=url, full_db_size=event["Z"])
    blob = dump_signed_hits(hits, os.environ["SEARCH_RESULT_HMAC_KEY"].encode())
    s3.put_object(Bucket=event["bucket"], Key=event["result_key"], Body=blob)
    logger.info("Task %s: %d hits in %d sequences", event["task_id"], len(hits), hits.searched_sequences)
    return {"pyhmmer_version": pyhmmer.__version__, "hits": len(hits), "searched_sequences": hits.searched_sequences}
