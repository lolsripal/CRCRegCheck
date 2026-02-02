import sys, subprocess
from .io import write_json

def run(args, ctx, logger):
    write_json(ctx.step_dir(0) / "args.json", vars(args))
    env = subprocess.check_output(["pip", "freeze"], text=True)
    (ctx.step_dir(0) / "env.txt").write_text(
        f"Python: {sys.version}\n\n{env}"
    )
