from dotenv import load_dotenv
load_dotenv()

import argparse, os, time
from datetime import datetime
from pathlib import Path

from .run_context import RunContext
from .log import setup_logger
from . import (
    step00_config, step01_geo, step02_probe_expr,
    step03_clinical, step04_gene_collapse, step05_de,
    step06_signatures, step07_promoters,
    step08_evo2, step09_report
)

STEPS = [
    step00_config.run,
    step01_geo.run,
    step02_probe_expr.run,
    step03_clinical.run,
    step04_gene_collapse.run,
    step05_de.run,
    step06_signatures.run,
    step07_promoters.run,
    step08_evo2.run,
    step09_report.run,
]

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--gse", required=True)
    p.add_argument("--platform", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--n_up", type=int, default=200)
    p.add_argument("--n_down", type=int, default=200)
    p.add_argument("--fdr", type=float, default=0.05,
                   help="BH FDR threshold for candidate-gene selection")
    p.add_argument("--promoter_window", type=int, default=1024,
                   help="half-window in bp; promoter = 2*N bp centred on the TSS")
    p.add_argument("--ensembl_server", default="https://grch37.rest.ensembl.org",
                   help="Ensembl REST server (GRCh37/hg19)")
    p.add_argument("--cms_labels", default=None,
                   help="CRCSC cms_labels_public_all.txt (Synapse syn4978511)")
    p.add_argument("--cms_column", default="CMS_final_network_plus_RFclassifier_in_nonconsensus_samples")
    p.add_argument("--evo2_base_url", default="https://health.api.nvidia.com/v1/biology/arc/evo2-40b")
    p.add_argument("--api_key_env", default="NVIDIA_API_KEY")

    p.add_argument("--resume", action="store_true")
    p.add_argument("--force", action="store_true")
    p.add_argument("--steps", type=int, nargs="*")

    args = p.parse_args()

    outdir = Path(args.outdir)
    if args.resume:
        runs = sorted(outdir.glob("RUN_*"))
        if not runs:
            raise RuntimeError("No previous runs found to resume")
        run_dir = runs[-1]
    else:
        run_id = datetime.now().strftime("RUN_%Y%m%d_%H%M%S")
        run_dir = outdir / run_id

    ctx = RunContext(run_dir)
    logger = setup_logger(ctx.logs_dir / "pipeline.log")
    logger.info("Starting pipeline")

    for i, step in enumerate(STEPS):
        if args.steps and i not in args.steps:
            continue

        done_flag = ctx.run_dir / ".checkpoints" / f"step_{i}.done"
        if args.resume and done_flag.exists() and not args.force:
            logger.info(f"STEP {i} already done — skipping")
            continue

        logger.info(f"STEP {i} start")
        t0 = time.time()
        step(args, ctx, logger)
        dt = time.time() - t0

        done_flag.parent.mkdir(exist_ok=True)
        done_flag.write_text("ok\n")

        logger.info(f"STEP {i} done in {dt:.2f}s")

    logger.info("Pipeline complete")
