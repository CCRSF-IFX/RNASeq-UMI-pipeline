# Current CCRSF RNA-seq source snapshot

This project was based on a read-only snapshot of the live CCRSF bulk RNA-seq
workflow on the NCI HPC. The source paths and SHA-256 hashes below were verified
on 2026-09-23 before modification.

| Repository file | Live source file | SHA-256 of live source |
| --- | --- | --- |
| `Snakefile` | `/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/rna/SnakefileCurrent` | `370925a274ea289cb1791052c5a8433053875907762bfb410fac8d3697ac3b5d` |
| `program.py` | `/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/program_slurm.py` | `9e9454d2fd869fe8f7de2f755cd08402c027ea9cbce384170f0a79e7c5cf6689` |
| `reference.py` | `/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/reference.py` | `8263333b8c7bc9427c6b65fe05714001e960d857113bff3676b10945c423101c` |
| `cluster.json` | `/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/cluster.json` | `0e577b8ea557f064bf38b19fc4b1c376251f6c41ad871741b210da7771228f13` |
| `submit.sh` | `/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/submit_slurm.sh` | `ed250d448b9d4b9f56e75b7af754261b88a138688e4574407c34b1eb8fde3595` |
| `rsemcounts.R` | `/mnt/ccrsf-ifx/Software/scripts/bin/currentsnake/rna/rsemcounts.R` | `7d8a3188075a835a93375ad284b94bde7138313ff76196b67d083dded3caba51` |

These hashes identify the unmodified inputs, not the files in this repository
after UMI support and safety controls were added. The live directory is not
treated as a Git upstream, and this project does not alter it.

The RNA choice in the live launcher was also checked: option `2` resolves to
`currentsnake/rna/SnakefileCurrent`. The launcher copies the shared
`reference.py`, `program_slurm.py`, `cluster.json`, and `submit_slurm.sh` files
listed above into a generated analysis directory.

## Deliberate differences from the snapshot

- R2 inline-UMI extraction with UMI-tools 1.1.6.
- Optional EVscope-inspired R1 UMI read-through handling, disabled by default.
- Strict mate/UMI validation and compact per-sample UMI summaries.
- Coordinate-sort/index, paired UMI-tools deduplication, name-collated FASTQ
  recovery, and final STAR realignment.
- Project-local pinned UMI environment and repository-local `rsemcounts.R`.
- Fail-closed UMI layout confirmation and paired-end checks.
- Delivery/archive actions and notification email disabled by default.
- Slurm launcher cleaned of hard-coded personal email addresses.
- Unit tests, documentation, attribution, and repository hygiene files.

The STAR and downstream bulk RNA-seq settings remain based on the exact source
snapshot above unless a change is explicitly documented in the repository
history.
