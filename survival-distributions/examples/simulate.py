"""Rebuild the shared CSV using only the Python standard library."""
import csv
import math
import random
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SEED = 417
SHAPE = 1.6
BASE_SCALE = 500.0
TIME_RATIO = 1.3


def main():
    rng = random.Random(SEED)
    with (ROOT / "data" / "simulated_units.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["hours", "event", "design_b"])
        for unit in range(600):
            design_b = unit % 2
            scale = BASE_SCALE * TIME_RATIO**design_b
            # Invert the Weibull CDF at a uniform draw, then censor independently.
            lifetime = scale * (-math.log1p(-rng.random())) ** (1 / SHAPE)
            follow_up = rng.uniform(250, 850)
            writer.writerow([f"{min(lifetime, follow_up):.8f}",
                             int(lifetime <= follow_up), design_b])


if __name__ == "__main__":
    main()
