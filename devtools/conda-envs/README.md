# Owner Conda environment tools

Owning review: uibcdf/elastnetmt#18; shared dependency ranges and provenance:
uibcdf/molsyssuite#107. These helpers manage development environments. They
neither qualify a release nor publish a package.

## Inputs and generation

`pyproject.toml` owns required runtime dependencies and Python bounds.
`devtools/requirements.yaml` owns ordinary environment tooling. The default test
file derives its fixed-source omissions and PyUnitWizard/MolSysMT bootstrap overlays from
`devtools/dependency_routes.toml`; the actual immutable Git inputs remain separate.

When a qualification route requires fixed Git source provenance, install its
reviewed source manifest with `pip install --no-deps --force-reinstall -r ...`.
An equal-version public Conda package can otherwise satisfy pip without being
replaced; its absence of the requested Git origin correctly fails the shared
installed-context check. Reinstallation retains normal `Requires-Python`
validation. This is a controlled-source qualification route, separate from
public dependency closure.

From any working directory:

```bash
ELASTNETMT_SUITE_ROOT=/path/to/accepted/sdk python /path/to/elastnetmt/devtools/broadcast_requirements.py --check
# Regenerate all six ordinary environment files after reviewing metadata/tools:
ELASTNETMT_SUITE_ROOT=/path/to/accepted/sdk python /path/to/elastnetmt/devtools/broadcast_requirements.py
```

Generation validates every document before writing. Check mode rejects drift
without mutation. The recipe, release plan, source manifests and specialized
3.13/3.14/importable environment files are outside its write scope. Recipe
changes retain their separate review and shared preflight; raw Jinja is never
loaded and dumped as ordinary YAML.

## Create and update

Use a Python interpreter with `PyYAML` and `packaging`, plus a clean MolSysSuite
SDK at `c866f0aa85f5fa0aec91973421eb23080daefdcc`. Point
`ELASTNETMT_SUITE_ROOT` to that SDK, or use the reviewed `.molsyssuite` checkout.
It is not installed into the scientific environment. Existing isolated checker
libraries under `.molsyssuite-tools` are visible only to the helper process.

```bash
python devtools/conda-envs/create_conda_env.py -n elastnetmt-dev -p 3.14 devtools/conda-envs/development_env.yaml
conda activate elastnetmt-dev
python devtools/conda-envs/update_conda_env.py devtools/conda-envs/development_env.yaml
```

Creation requires a new environment name and defaults to Python 3.14. Updates
target the executing interpreter's active Conda prefix with `--prune`; review
that manifest before removing unlisted packages. Both operations use strict
channel priority, an argument vector and checked exit status. Temporary YAML
is cleaned on success or failure, with no working-directory or source-file
mutation. `MAMBA_EXE`/`CONDA_EXE` or the executable search path select the manager;
Mamba does not require a second Conda executable.

The whole selected minor must fit both project metadata and the input Python
selector. Existing patch/build restrictions need explicit review rather than
silent widening. Routine development requires 3.14. Fixed-source environment
selection follows its recorded contexts: the ordinary test file is for 3.11/3.12,
the specialized files for 3.13 and 3.14 respectively. Creating an environment
does not install those Git providers; execute the reviewed source route and
actual context preflight separately before scientific tests.

## Private Forgejo provider check

The `forgejo-3.14` context uses a [Linux Python 3.14 test environment](test_env_forgejo_py314.yaml) with
seven [fixed Git sources](../requirements/forgejo_py314.txt). It is a manual
integration check. The preserved `ci-3.14` context still selects the historical
GitHub inputs. Public package availability requires separate evidence.

Run from the repository root with the SDK selected above. Check the source
inventory before scheduling the installation.

```bash
python devtools/check_dependency_routes.py --context forgejo-3.14 --declared-only
```

Use a **disposable** environment created from `test_env_forgejo_py314.yaml`
with the required Rust toolchain. The private environment explicitly includes
Jinja2 for MolSysMT. It omits AmberTools and OpenFF Toolkit, which are outside
the seven providers' runtime requirements. With Python 3.14, AmberTools 26.0
bundled tools requiring NumPy below 2, and the OpenFF Toolkit base package
declared Python dependencies absent from the Conda solve. Both caused `pip check`
failures before installing ElastNetMT. The hosted `test_env_py314.yaml`
retains its original scientific environment.

Reserve a heavy-work turn on Ixtlilton for the solve,
build and full suite. Keep the shared development prefix unchanged.

The SDK records credential-free HTTPS identities. From a checkout with the
verified MolI SSH origin, the following subshell uses that SSH transport for
the seven private repositories. It leaves the user's Git configuration intact.

```bash
(
  set -eu
  origin=$(git remote get-url origin)
  case "$origin" in
    ssh://*/MolI/elastnetmt.git) forgejo_base=${origin%elastnetmt.git} ;;
    *) echo "Check the MolI SSH origin first" >&2; exit 1 ;;
  esac
  git_config_index=${GIT_CONFIG_COUNT:-0}
  export "GIT_CONFIG_KEY_$git_config_index=url.${forgejo_base}.insteadOf"
  export "GIT_CONFIG_VALUE_$git_config_index=https://git.uibcdf.org/MolI/"
  export GIT_CONFIG_COUNT=$((git_config_index + 1))
  python -m pip install --no-deps --force-reinstall -r devtools/requirements/forgejo_py314.txt
)
```

For a wheel candidate, set `ENM_WHEEL` to its absolute path and `ENM_SCRATCH`
to an existing disk-backed directory outside the checkout. Use a disposable
environment located outside the checkout. Start at the repository root.
The five provider cases run in a fresh working directory. Isolated Python
mode and pytest's importlib mode avoid adding the working directory and
test tree to the import path. Editable installations can still redirect
imports, so verify the actual module locations before and after the tests.

```bash
(
  set -eu
  checkout=$PWD
  : "${ENM_WHEEL:?set the absolute wheel path}" "${ENM_SCRATCH:?set the scratch directory}"
  run=$(mktemp -d "$ENM_SCRATCH/elastnetmt-wheel.XXXXXXXX")
  printf 'Verification records in %s\n' "$run"
  cd "$run"
  unset PYTHONPATH
  python -m pip install --no-deps --force-reinstall "$ENM_WHEEL"
  python -m pip check
  python "$checkout/devtools/check_dependency_routes.py" --context forgejo-3.14 --check-installed > providers.json
  verify_elastnetmt_wheel() {
    python -I "$checkout/devtools/native_wheel.py" "$ENM_WHEEL" \
      --inventory "$checkout/devtools/conda-build/native_resources.toml" --checkout "$checkout"
  }
  verify_elastnetmt_wheel > before.json
  python -I -c "import molsysviewer"
  test_status=0
  python -I -m pytest --receptor=llm --import-mode=importlib -q \
    --junitxml=providers.xml "$checkout/tests/integration/test_provider_contract.py" || test_status=$?
  verify_elastnetmt_wheel > after.json
  cmp before.json after.json
  exit "$test_status"
)
```

Require all five provider cases to pass without skips. Keep the
[two add-on source controls](../../devguide/testing_strategy.md#check-the-molecular-providers)
separate because their test module adds the checkout to the import path.
The installed check compares each
provider's recorded Git origin and commit with the selected manifest.
The wheel checks compare the filename and metadata tags, the runtime files
against the inventory and both import roots against the installed wheel.
An editable checkout or a matching version from another source fails the
origin check. Keep the source and artifact results separate
in [MolI/elastnetmt#15](https://git.uibcdf.org/MolI/elastnetmt/issues/15).

## Administrative verification

```bash
ELASTNETMT_SUITE_ROOT=/path/to/accepted/sdk python -m unittest discover -s devtools/tests -p test_environment_tools.py
```

The independent governance job checks generated inputs and runs these guards.
The tests simulate Conda; they do not mutate an actual environment. Source-free
production/development/docs installation evidence and exact-candidate scientific
and installed-package gates remain separate prerequisites under #18.
