# Release runtime

`gfapdefinisher` is MIT-licensed (see `LICENSE`) and requires Python >= 3.11.

## Reviewer record

| Item | Value |
| --- | --- |
| Source commit | `1cf79ee9c027f1f90539c0df6300029381c89001` (branch `release/packaging-pin`, built from baseline `8b444d3eac033c5eca15e5e0f51b076906443ee1`) |
| Build recipe | `Containerfile` + `.github/workflows/container.yml` (GitHub Actions run 46370062243) |
| Image | `ghcr.io/pgonzale60/gfapdefinisher@sha256:9e5b0fd7b59861559160d974c9df4e0d9227df6d500526fd95c47667d943beb9` (linux/amd64) |
| Base image | `python:3.11.18-slim-bookworm@sha256:ef56ae98435cc40d8a27020b0b32a9941515acd5840f0fba34858bb34dd362d1` |
| Python | 3.11.18 |
| Python dependencies | `requirements.lock` (hash-pinned, exported from `uv.lock`): networkx 3.6.1, pyfaidx 0.9.2.2, packaging 26.3 |
| minimap2 | 2.30-r1287, upstream `minimap2-2.30_x64-linux.tar.bz2`, SHA-256 `b4c0677f282f448dac7bc1cd2fe5a45d12cb07a8b1edc316a45a26bbf75b7f07` |
| seqkit | v2.10.0, upstream `seqkit_linux_amd64.tar.gz`, SHA-256 `d8b160af8548639691a6f2ad153bff068c8047a3f99f61ea16ee50cf2e793dab` |

Debian packages (`procps`) are installed from the base image's apt snapshot at build time and are not version-pinned;
the image digest is the immutable record.

The image is amd64 only because upstream minimap2 publishes no arm64 Linux binary.

## Rebuild

```bash
docker buildx build --platform linux/amd64 --build-arg SOURCE_COMMIT=$(git rev-parse HEAD) -f Containerfile -t gfapdefinisher .
```

A rebuild reproduces the pinned inputs, not the digest bit-for-bit. Release images come from the CI workflow, which
pushes `ghcr.io/<repo>:sha-<commit>`, records build provenance and prints the digest in the job summary.

## Run

```bash
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD:/work" -w /work \
    ghcr.io/pgonzale60/gfapdefinisher@sha256:9e5b0fd7b59861559160d974c9df4e0d9227df6d500526fd95c47667d943beb9 \
    gfapdefinisher report --gfa asm.p_utg.gfa.gz --out ledger.tsv

singularity exec docker://ghcr.io/pgonzale60/gfapdefinisher@sha256:9e5b0fd7b59861559160d974c9df4e0d9227df6d500526fd95c47667d943beb9 \
    gfapdefinisher --help          # apptainer exec works the same way
```

## Validation record

| Check | Result |
| --- | --- |
| Docker (amd64, uid 1234, read-only rootfs) | `finish --end-evidence`, `curate --recipe`, `report`, seqkit and minimap2 ran on the DF5120 benchmark files |
| Singularity 3.11.4, Farm22, clean `PATH`, no wrapper | `gfapdefinisher`, minimap2 2.30-r1287 and seqkit v2.10.0 resolve inside the image |
| DF5120 `test_full` (LSF 886790, fresh extraction of `df5120-validation-v1.tar`, pipeline `ddd1b3c`) | `GFAPDEFINISHER` task completed; `scripts/verify_release_example.py` passed: assembly, AGP, components, mitochondrial FASTA, applied HiFi patch and cohort summary match the frozen example |
| Evidence paths in that task | `inputs.json`: mode `reviewed_replay` (curate recipe replay), `native_phase_evidence: true` (`finish --end-evidence`), `raw_gfa`, `raw_ont_paf`, `ont_reads`, `hifi_reads` |

| Registry pull by digest, Farm22 Singularity 3.11.4 | `singularity pull docker://ghcr.io/pgonzale60/gfapdefinisher@sha256:9e5b0fd7…` succeeded anonymously; tools resolve from a clean `PATH` |
| DF5120 `test_full` with the module's own pinned container, no SIF override (LSF 888838, `-resume`, only `GFAPDEFINISHER` re-executed, pipeline `ddd1b3c`) | Nextflow pulled the digest from GHCR; `verify_release_example.py` passed against the frozen example |

Not verified: Apptainer (not installed on the test hosts).
