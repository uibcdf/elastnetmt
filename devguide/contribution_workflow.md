# Contribution Workflow

Start with the [development checkpoint](CHECKPOINT.md) and the
[repository instructions](../AGENTS.md).

## Starting work

Check `git status --short --branch` and preserve any existing work.
Base new branches on `main` from Forgejo. Use the
[tracker guide](ISSUE_TRACKING.md) for issue identities.

## Implementation checklist

- [ ] Check for an existing [reusable tool](../MOLSYSSUITE_GUIDE.md#modular-reusable-tools).
- [ ] Use PyUnitWizard for physical quantities and ArgDigest for public argument validation.
- [ ] Follow the [API conventions](api_conventions.md).
- [ ] Add or update the tests that exercise the affected behavior.

## Verification

- Follow the [testing strategy](testing_strategy.md) for focused checks and full runs.
- Review docstrings against the [documentation standards](documentation_standards.md).

## Submitting work

Describe the change, tested revision, results and untested scope.
Follow the [suite review and direct-push policy](../MOLSYSSUITE_GUIDE.md#direct-pushes-and-validation-checkpoints).

## Dependencies

When dependencies change, review the [acquisition rules](../MOLSYSSUITE_GUIDE.md#dependencies-and-ci-acquisition),
`pyproject.toml`, `elastnetmt/_depdigest.py`, `devtools/requirements.yaml`
and the [environment and source routes](../devtools/conda-envs/README.md).
