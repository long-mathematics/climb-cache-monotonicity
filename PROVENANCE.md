# Source provenance

The release combines research from October 11 through November 10, 2026, recovered and audited on November 26, 2026.

| Archive directory | Recovered material | Treatment |
|---|---|---|
| `archive/floor_2026-11-09/` | Original uploaded `climb_floor_foliation.tex`, `gapcert.py`, `gapcert_results.log`, `verify_floor.py` | Original bytes preserved; “foliation” terminology corrected in current manuscript |
| `archive/prefix_2026-10-11/` | Files from the original `climb_prefix_sources_2026_10_11.zip`, recovered through the author's authenticated conversation attachment | Original proofs, scripts and records preserved; repeated-zero injection and miss bound audited |
| `archive/primitive_2026-11/` | Files from the original `climb_primitive_kernel_progress.zip`, recovered through the author's authenticated conversation attachment | Original structural proofs, support-lifting verifier and partial C=5 records preserved |

`archive/SHA256.json` identifies every preserved file. These files are historical working drafts, not the current claim ledger. Their broad or numerical assertions should not be read independently of `AUDIT.md`.

The consolidated `paper/climb_cache_monotonicity.tex` is newly assembled, not a recovered original. It incorporates audited original arguments, adds a self-contained support-lifting proof reconstructed from the research record, and corrects scope and terminology. Its author is Christopher D. Long. The initial consolidated version was dated November 26, 2026; the first Hexagon version is dated November 30, 2026. The December 3 revision incorporates the research notes on transport, three-level catalogues, Zipf exponents and slice matching. It adds coefficientwise positivity through capacity five, the proof at reciprocal transitions and the conditional avoidance formula. [Version history and source commits](SUBMISSION.md)

The verification scripts were independently reconstructed during the present audit, except `check_whole.py`, which wraps the recovered original whole-catalogue checker and asserts that every reported negative-coefficient count is zero. The floor and injection arguments were read and rederived, and the primitive generator and direct F/G comparison were written before the original later ZIPs were recovered. The resulting primitive coefficient counts agree exactly with the historical table. Fresh records in `results/` are distinct from historical records under `archive/`.

The original separate support-lifting ZIP was not required for this reconstruction: the structural ZIP contains its exact verifier, and the support identity is fully restated and proved in the current paper.

The third-party Coester paper is cited, not redistributed. Private conversation transcripts, browser state, local paths, virtual environments and temporary assets are excluded from this repository.

The November 30 revision adds analytic near-uniform, quadratic-response, eventual log-radial and strict-miss consequences, with independently implemented supplementary checks in `scripts/check_extensions.py`. OpenAI Codex assisted with proofs, exposition, code and citation review under the author's direction. The author confirmed that some parts have been checked and understood by a human. AI review and exact arithmetic are not asserted to be full human review or proof-assistant formalization. The submission license chosen by the author is CC BY 4.0.

## December 5 research recovered on December 7

The [original ZIP](research/capacity6/CLIMB_Zipf_Certificates_2026-12-05.zip) preserves the note, editable sources, supporting calculations, generation scripts and all 51 witnesses against commit `7ae3c934f1d36e4ff5e536b0338e217347740415`. Its SHA-256 is `3008c7d6ef1c07ff7122a2718d6356acefe870f66a2d64e2979d3182c4e2b196`. The separately recovered PDF and the archived PDF have identical Poppler text despite different file hashes.

The [revised supplement](research/capacity6/RESEARCH_NOTE.tex) adds proof details and checked examples, corrects the thesis author's given name and updates reproduction instructions. The original archive retains its historical text. The repository copy of the verifier additionally rejects optimized Python, invalid case ranges and duplicate coverage. [Audit and replay](research/capacity6/) document the independent checks. This AI-assisted internal review makes no new statement about human review of either manuscript.
