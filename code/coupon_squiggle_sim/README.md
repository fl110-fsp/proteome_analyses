# Coupon collector vs nanosim squiggle ID

Compares classical abundance-based coverage (coupon collector / exact detection probability) to coverage after nearest-centroid identification of nanosim events. Default simulator version is `v10.4` (outputs under `coupon_squiggle_sim_v104/`). Pass `--sim-version v10.3` to reproduce the earlier tree.

Hybrid device capacity (outer failure model × pore counts) is in `run_hybrid_device_coupon.py`.

## Setup

```bash
cd /home/ec2-user/proteome_analyses
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements-coupon-squiggle.txt
pip install -e /home/ec2-user/nanosim[fast]
```

## Run

```bash
source .venv/bin/activate
python -m code.coupon_squiggle_sim.run_analysis --workers 8
python -m code.coupon_squiggle_sim.run_hybrid_device_coupon
python -m code.coupon_squiggle_sim.run_hybrid_device_coupon --join-id
```

Useful flags:

- `--panels beck` or `--panels blood`
- `--sim-version v10.4` (default) or `v10.3`
- `--skip-sim` reuse existing parquet events
- `--overwrite` regenerate nanosim shards
- `--n-runs 2 --n-per-run 10` (defaults)

## Outputs

- `results/coupon_squiggle_sim_v104/{beck,blood}/` tables and JSON summaries (v10.4)
- `figures/coupon_squiggle_sim_v104/{beck,blood}/` seaborn plots
- `results/hybrid_device_coupon_100k_grid/`, `figures/hybrid_device_coupon_100k_grid/` (pore grid includes 100k; earlier `hybrid_device_coupon/` kept)

Coverage is reported at 1k, 10k, 100k, 1M, 10M, and 1B reads, and at hybrid-device event capacities.
