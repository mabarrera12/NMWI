#!/usr/bin/env python
"""
convert_classifier_to_blocks.py

Splits a QIIME 2 naive Bayes classifier (.qza) into small blocks, so that
classification can later load one block at a time and use much less RAM.

Nothing in the model is changed: the blocks are exact copies of its rows.

Run once, inside the QIIME 2 2024.10 environment, with ~40 GB of RAM:

  python convert_classifier_to_blocks.py \
      --classifier silva_classifier.qza \
      --out silva_blocks \
      --test-reads SRR14705854/3_SRR14705854_rep-seqs_single.qza
"""
import argparse
import hashlib
import json
import os
import resource
import sys
import time

import joblib
import numpy as np
import sklearn
from scipy.special import logsumexp
from sklearn.pipeline import Pipeline
from qiime2 import Artifact


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def peak_ram_gb():
    # ru_maxrss is in KB on Linux
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--classifier", required=True, help="classifier .qza")
    p.add_argument("--out", required=True, help="new output folder for the blocks")
    p.add_argument("--block-size", type=int, default=5000,
                   help="taxa per block (default 5000, ~330 MB each)")
    p.add_argument("--test-reads", help="optional rep-seqs .qza to check the blocks")
    args = p.parse_args()

    if os.path.exists(args.out) and os.listdir(args.out):
        sys.exit(f"ERROR: {args.out} already exists and is not empty")
    os.makedirs(args.out, exist_ok=True)
    t0 = time.time()

    # -------------------------------------------------------------------------
    # 1. Load the classifier exactly as QIIME 2 does (same transformer)
    # -------------------------------------------------------------------------
    print("Loading classifier (needs a lot of RAM)...", flush=True)
    artifact = Artifact.load(args.classifier)
    pipeline = artifact.view(Pipeline)
    feat_ext = pipeline.named_steps["feat_ext"]
    nb = pipeline.named_steps["classify"]

    W = nb.feature_log_prob_          # one row per taxon, one column per k-mer slot
    n_classes, n_features = W.shape
    print(f"  {n_classes} taxa x {n_features} features, dtype {W.dtype}", flush=True)

    # -------------------------------------------------------------------------
    # 2. Save the small parts: k-mer step, taxon names, priors
    # -------------------------------------------------------------------------
    joblib.dump(feat_ext, os.path.join(args.out, "feat_ext.joblib"))
    np.save(os.path.join(args.out, "classes.npy"), np.asarray(nb.classes_).astype(str))
    np.save(os.path.join(args.out, "class_log_prior.npy"), nb.class_log_prior_)

    # -------------------------------------------------------------------------
    # 3. Save the big table in blocks of rows (exact copies)
    # -------------------------------------------------------------------------
    blocks = []
    for start in range(0, n_classes, args.block_size):
        end = min(start + args.block_size, n_classes)
        name = f"block_{len(blocks):04d}.npy"
        path = os.path.join(args.out, name)
        np.save(path, np.ascontiguousarray(W[start:end]))
        blocks.append({"file": name, "start": start, "end": end, "sha256": sha256(path)})
        print(f"  saved {name}: taxa {start}-{end - 1}", flush=True)

    # -------------------------------------------------------------------------
    # 4. Optional check: block scores must equal the full-model scores exactly
    # -------------------------------------------------------------------------
    check = None
    if args.test_reads:
        print("Checking blocks against the full model...", flush=True)
        from q2_types.feature_data import DNAIterator
        from q2_feature_classifier._skl import _extract_reads

        _, X = _extract_reads(Artifact.load(args.test_reads).view(DNAIterator))
        Xv = feat_ext.transform(X)

        full = nb.predict_joint_log_proba(Xv)
        parts = []
        for b in blocks:
            Wb = np.load(os.path.join(args.out, b["file"]))
            parts.append(Xv @ Wb.T)
        blocked = np.hstack(parts) + np.load(os.path.join(args.out, "class_log_prior.npy"))

        check = {
            "reads": int(Xv.shape[0]),
            "identical": bool(np.array_equal(full, blocked)),
            "max_abs_diff": float(np.max(np.abs(full - blocked))),
            # same formula as scikit-learn predict_proba
            "same_proba": bool(np.array_equal(
                nb.predict_proba(Xv),
                np.exp(blocked - np.atleast_2d(logsumexp(blocked, axis=1)).T))),
        }
        print(f"  {check}", flush=True)

    # -------------------------------------------------------------------------
    # 5. Record what was done
    # -------------------------------------------------------------------------
    meta = {
        "source_classifier": os.path.abspath(args.classifier),
        "source_uuid": str(artifact.uuid),
        "source_sha256": sha256(args.classifier),
        "n_classes": n_classes,
        "n_features": n_features,
        "dtype": str(W.dtype),
        "block_size": args.block_size,
        "blocks": blocks,
        "sklearn_version": sklearn.__version__,
        "numpy_version": np.__version__,
        "check": check,
        "peak_ram_gb": round(peak_ram_gb(), 2),
        "minutes": round((time.time() - t0) / 60, 1),
    }
    with open(os.path.join(args.out, "blocks.json"), "w") as fh:
        json.dump(meta, fh, indent=2)

    print(f"Done. {len(blocks)} blocks in {args.out} "
          f"(peak RAM {meta['peak_ram_gb']} GB, {meta['minutes']} min)")
    if check and not check["identical"]:
        sys.exit("WARNING: block scores differ from the full model")


if __name__ == "__main__":
    main()