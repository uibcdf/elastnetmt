# Development validation records

[Return to the checkpoint](../CHECKPOINT.md). These runs used Linux x86_64
and Python 3.14.10. Counts belong to the indicated source and environment.
Selections overlap across runs.

## Source tag 0.3.1 on 12 December 2026

The last full run used `ce976cc8b429642b6894b38ad05aea801657d8a8`.
After the ESSA2 assertion was corrected in `0c303e8`, all 474 cases passed
from source. The source environment included local changes to SMonitor
and MolSysViewer. In a separate installation, 463 passed and 11 skipped.
With the examples and optional dependencies available, all 474 passed
against the same wheel. Its 84 runtime files matched before and after
the installed checks. [Installation procedure](../../devtools/conda-envs/README.md#private-forgejo-provider-check)

| Local build at `ce976cc` | SHA-256 |
| --- | --- |
| `elastnetmt-0.3.0.tar.gz` | `2274a81c0dd2b67ade81db80257fe090ae63bf18f1c3e3647d0bc1451e526652` |
| `elastnetmt-0.3.0-cp311-abi3-linux_x86_64.whl` | `318933f3c0bdf1f51b5a4f531042121fffb228e02cccfc3e442b1628709181eb` |

The [annotated tag](https://git.uibcdf.org/MolI/elastnetmt/src/tag/0.3.1)
has object ID `dc290a65bbe37d5e2ead58afc2e26b5485bd66d3` and commit
`cd0d9835b3fc5c63bda22c1f21fb4eea04637cf7`. Only the version identifiers
changed from `ce976cc`. The clean tagged tree passed 67 selected checks
using the verified local extension. The tag identifies source only.
No 0.3.1 wheel or Conda package was published.

## Reference calculations on 14 December 2026

The [scientific results](2026-12-14-scientific.json) record the exact
revisions, input hashes, numerical measurements and commands for `e9be148`.
The development MolSysMT source passed 45 selected tests. The earlier pin
passed 38 and skipped five crystal and two optimizer-history cases.
Both used the same MolSysMT extension. Use `molsysmt_source` to identify
the source snapshots where the generated version reads `0+unknown`.

The HP35 positive endpoint converged at observation 1,418, with gradient
RMS 4.33 kJ/mol/nm against a threshold of 10. The 360-observation control
exhausted its budget. For 181L the two-generation replay matched the selected
representatives, final coordinates and energies under shared initialization.
The four minimizations stopped above tolerance.

For a replay use OpenMM 8.6.1, one CPU thread and a ProDy checkout at
`cfbbacc60722074c9e91f802f04dba0caee2f1f9` on `PYTHONPATH`.
The [sampling plan](../anm_sampling_plan.md#short-dynamics-of-cluster-representatives)
describes the mechanical setup. Each `output_sha256` identifies the original
command output. The JSON retains the selected measurements, while the raw
output files stayed local.

## View integration on 25 December 2026

The [viewer results](2026-12-25-view.json) record the test identifiers,
native hashes and revisions for `437b2f2`. The `origin_main` field records
the remote tip at the time of the run. All three selections used MolSysMT
`4c120436` and existing local native extensions.

| Selection | MolSysViewer | Passed | Coverage |
| --- | --- | ---: | --- |
| `reception` | `f91a6164` | 29 | Add-on, cache, Studio, rendering and notifications |
| `forgejo` | `cc5dbd34` | 33 | Same cases plus the other four provider cases with the seven pinned sources |
| `confirmed` | `f91a6164` | 2 | Demo and excluded-region export repeated on the committed tree |

The two viewer commits shared a package tree and build metadata. The
Studio worker test timed out when the sandbox denied writes to the
local asyncio socket. It passed with that socket available.
[Provider pair and installation limits](../pending_proposals/adopt_required_python_314.md#view-integration-2026-12-25)

## Development check on 26 December 2026

The [seven focused checks](../testing_strategy.md#check-the-molecular-providers)
passed at `437b2f2` with the editable development sources MolSysViewer
`58d7d5cf72bad8e95f6933f8ba7b7d3bb6a3dcff` and MolSysMT
`8597cc76cd5079e2dac24475e328f6020f980a96`. This run reused local native
extensions and the Pytest Receptor 1.2.1 source.

In the shared `MolI_dev@3.14` environment, `python -m pip check` exited
with status 1. OpenFF Toolkit 0.19.1 lacked `openff-forcefields`,
`openff-interchange`, `openff-nagl` and `openff-nagl-models`.
The [isolated Forgejo environment](../../devtools/conda-envs/README.md#private-forgejo-provider-check)
omits that optional bundle. Use a disposable installation for dependency
qualification and check the installed origins there.
