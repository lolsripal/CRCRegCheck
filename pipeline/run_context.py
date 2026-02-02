from dataclasses import dataclass
from pathlib import Path

@dataclass
class RunContext:
    run_dir: Path

    def step_dir(self, n: int) -> Path:
        mapping = {
            0: "00_config",
            1: "01_raw_geo",
            2: "02_parsed_geo",
            3: "03_expr_probe",
            4: "04_expr_gene",
            5: "05_clinical",
            6: "06_de",
            7: "07_signatures",
            8: "08_promoters",
            9: "09_evo2_requests",
            10: "10_evo2_responses",
            11: "11_evo2_scores",
        }
        d = self.run_dir / mapping[n]
        d.mkdir(parents=True, exist_ok=True)
        return d

    @property
    def logs_dir(self) -> Path:
        d = self.run_dir / "logs"
        d.mkdir(parents=True, exist_ok=True)
        return d

    @property
    def reports_dir(self) -> Path:
        d = self.run_dir / "reports"
        d.mkdir(parents=True, exist_ok=True)
        return d

    def done_marker(self, step_num: int) -> Path:
        d = self.run_dir / ".checkpoints"
        d.mkdir(parents=True, exist_ok=True)
        return d / f"step_{step_num:02d}.done"

    def is_done(self, step_num: int) -> bool:
        return self.done_marker(step_num).exists()

    def mark_done(self, step_num: int) -> None:
        self.done_marker(step_num).write_text("ok\n")