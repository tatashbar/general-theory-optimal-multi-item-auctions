# Third-party material

The repository contains material by others. It keeps its own licence and is not covered by the grants of the author in `LICENSE`.

| Path | Source | Copyright and licence |
|---|---|---|
| `code/fang/fangrepo/` | Unmodified copy of https://github.com/Baymax-ray/two-bidder-two-item-dsic-certificates at commit fb8a1222446c0543bd9f875b142ccbc32c3c1833; only `manuscript/manuscript.pdf` is omitted | Copyright (c) 2026 Jiarui Fang. Text, data and certificates CC BY 4.0 (`fangrepo/LICENSE`); Python files MIT (`fangrepo/LICENSE-SOFTWARE`) |
| `code/fang/components.json` | Numbers extracted from that repository and rearranged | CC BY 4.0 (Jiarui Fang); changed in arrangement only |
| `code/fang/math.log`, `v5_excerpt.log`, `predecessor_excerpt.log`, `reserve.log` | Outputs of Fang's programs | As the repository above |
| `code/butler/exact_cert_dsic_b2_m10.npz`, `verify_all_certificates.py`, `lean/`, `LICENSE-Butler` | Copied unchanged from https://github.com/joe-butler-23/auction-bic-dsic-certificates, release v5.0.0, commit 5472caf9d3d82526accc6ba0e33ede9ce9c72d38 | Copyright (c) 2026 Joe Butler, MIT License (`LICENSE-Butler`) |
| `code/butler/atashbar/programs_B/fang_stream_manifest.json` | Unmodified file of Fang's repository | Copyright (c) 2026 Jiarui Fang, CC BY 4.0; see `code/butler/atashbar/NOTICE.md` |

The rest of `code/butler/atashbar/` comes from the author's earlier repository https://github.com/tatashbar/bic-dsic-gap-two-bidders-two-uniform-items and keeps its `LICENSE` and `NOTICE.md`; the paths `verification/programs_A` and `verification/programs_B` named there refer to `programs_A` and `programs_B` in that folder.

## Steps that execute third-party code

- `sh verify.sh` (the default run) calls `fang/audit.py fangrepo`, which imports `mechanism.py` from `fang/fangrepo/certificate/reserve_parameter/` to compare menus. `fang/upper.py fangrepo` reads data files of the snapshot and runs none of its code.
- `sh verify.sh full` also calls `butler/reconstruct.py`, which imports Butler's checker `butler/verify_all_certificates.py`, and runs scripts in `butler/atashbar/` from the author's earlier repository.
- The separate replay `verification/reproduce_all.py` in `fang/fangrepo/` is Fang's own driver.

Nothing here is endorsed by the authors of the third-party material.
