"""Administrative guards exercise the actual shared source/context preflight."""

from __future__ import annotations

import json
import shutil
import unittest

from devtools.tests import test_distribution_contract as fixtures


class TestSourceRoutes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        fixtures.TestDistributionContract.setUpClass.__func__(cls)
        from devtools.scripts import dependency_routes

        cls.routes = dependency_routes

    def setUp(self):
        fixtures.TestDistributionContract.setUp(self)
        # Historical fixtures belong to archive guards, not current routes.
        for name in ("meta.yaml", "resources.toml", "release_plan.example.toml"):
            (self.root / "devtools/conda-build" / name).unlink()
        (self.root / "elastnetmt/model/old_anm.py").unlink()
        shutil.copy2(fixtures.ROOT / "pyproject.toml", self.root / "pyproject.toml")
        for name in [
            "devtools/conda-envs",
            "devtools/requirements",
            "devtools/dependency_routes.toml",
        ]:
            source, target = fixtures.ROOT / name, self.root / name
            if source.is_dir():
                shutil.copytree(source, target)
            else:
                shutil.copy2(source, target)
        for name in ("meta.yaml", "release_plan.example.toml"):
            shutil.copy2(
                fixtures.ROOT / "devtools/conda-build" / name,
                self.root / "devtools/conda-build" / name,
            )

    def audit(self, **kwargs):
        return self.routes.audit(self.root, **kwargs)

    def test_all_current_routes_and_source_contexts_are_classified(self):
        result = self.audit()
        self.assertEqual(result["schema"], "molsyssuite.dependency-routes@3")
        self.assertEqual(len(result["routes"]), 19)
        self.assertEqual(len(result["source_routes"]), 21)
        self.assertEqual(len(result["contexts"]), 8)
        self.assertEqual(result["qualification"], "declared-only")
        self.assertNotIn("installed_sources", result)

    def test_every_scientific_minor_requires_viewer_and_same_fixed_molecular_provider(
        self,
    ):
        result = self.audit()
        sources = {route["id"]: route for route in result["source_routes"]}
        revisions = set()
        minors = set()
        for context in result["contexts"]:
            if not context["name"].startswith("ci-"):
                continue
            selected = {
                sources[key]["name"]: sources[key] for key in context["sources"]
            }
            self.assertIn("molsysviewer", selected)
            self.assertEqual(selected["molsysviewer"]["role"], "integration")
            revisions.add(selected["molsysmt"]["commit"])
            minors.add(context["python_minor"])
        self.assertEqual(minors, {"3.11", "3.12", "3.13", "3.14"})
        self.assertEqual(len(revisions), 1)

    def test_forgejo_uses_distinct_pins_for_the_same_python_314_providers(self):
        result = self.audit(context="forgejo-3.14")
        contexts = {item["name"]: item for item in result["contexts"]}
        sources = {item["id"]: item for item in result["source_routes"]}
        current = contexts["forgejo-3.14"]
        hosted = contexts["ci-3.14"]
        self.assertEqual(
            hosted["environment"], "devtools/conda-envs/test_env_py314.yaml"
        )
        self.assertEqual(
            current["environment"], "devtools/conda-envs/test_env_forgejo_py314.yaml"
        )
        hosted_deps = set(hosted["bootstrap_selectors"])
        private_deps = set(current["bootstrap_selectors"])
        self.assertEqual(
            hosted_deps - private_deps, {"ambertools", "openff-toolkit-base >=0.17.1"}
        )
        self.assertEqual(private_deps - hosted_deps, {"jinja2 >=3.1.2"})
        self.assertEqual(current["python_minor"], "3.14")
        expected = {sources[key]["name"]: sources[key] for key in hosted["sources"]}
        actual = {sources[key]["name"]: sources[key] for key in current["sources"]}
        self.assertEqual(actual.keys(), expected.keys())
        for name, source in actual.items():
            with self.subTest(name=name):
                self.assertEqual(source["role"], expected[name]["role"])
                self.assertEqual(source["url"], f"https://git.uibcdf.org/MolI/{name}")
                self.assertEqual(source["install"], "pip-no-deps-git")
                self.assertEqual(
                    source["input"], "devtools/requirements/forgejo_py314.txt"
                )
        for name in ("molsysmt", "molsysviewer"):
            self.assertNotEqual(actual[name]["commit"], expected[name]["commit"])

    def test_forgejo_manifest_changes_require_review(self):
        path = self.root / "devtools/requirements/forgejo_py314.txt"
        path.write_text(
            path.read_text().replace("git.uibcdf.org/MolI", "github.com/uibcdf")
        )
        with self.assertRaisesRegex(ValueError, "source input changed"):
            self.audit(context="forgejo-3.14")

    def test_forgejo_preflight_rejects_one_historical_provider(self):
        """Exercise the SDK with synthetic PEP 610 records for both source contexts."""
        routes = {item["id"]: item for item in self.audit()["source_routes"]}
        selected = {
            route["name"]: route
            for key, route in routes.items()
            if key.endswith("-forgejo")
        }

        class Distribution:
            version = "1.0.0"

            def __init__(self, name):
                self.name = name

            def read_text(self, filename):
                assert filename == "direct_url.json"
                route = selected[self.name]
                return json.dumps(
                    {
                        "url": route["url"] + ".git",
                        "vcs_info": {
                            "vcs": "git",
                            "commit_id": route["commit"],
                            "requested_revision": route["commit"],
                        },
                    }
                )

        options = dict(
            context="forgejo-3.14",
            check_installed=True,
            python_version="3.14.10",
            distribution_for=Distribution,
        )
        result = self.audit(**options)
        self.assertEqual(
            {item["name"] for item in result["installed_sources"]}, set(selected)
        )
        selected["molsysviewer"] = routes["molsysviewer-3.14"]
        with self.assertRaisesRegex(ValueError, "source molsysviewer-forgejo"):
            self.audit(**options)

    def test_native_recipe_audit_does_not_claim_native_or_release_qualification(self):
        route = next(
            route
            for route in self.audit()["routes"]
            if route["kind"] == "native-abi3-dependencies"
        )
        self.assertEqual(route["abi3_minimum"], "3.11")
        self.assertEqual(route["artifact_subdirs"], ["linux-64", "osx-arm64"])
        self.assertEqual(route["python_versions"], ["3.11", "3.12", "3.13", "3.14"])
        self.assertEqual(route["qualification"], "declared-only")
        self.assertFalse(route["native_bytes_verified"])
        self.assertEqual(
            set(route["input_sha256"]),
            {
                "pyproject.toml",
                "devtools/conda-build/meta.yaml",
                "devtools/conda-build/release_plan.example.toml",
            },
        )
        self.assertFalse(
            (fixtures.ROOT / "devtools/conda-build/release_plan.toml").exists()
        )

    def test_native_recipe_cannot_hide_python_abi_or_runtime_drift(self):
        path = self.root / "devtools/conda-build/meta.yaml"
        original = path.read_text()
        for old, new in (
            ("python-abi3 3.11.*", "python-abi3 3.12.*"),
            ("    - depdigest\n", ""),
            ("    - python >=3.11,<3.15", "    - python >=3.11"),
            (
                "python_version_independent: true",
                "python_version_independent: true\n  noarch: python",
            ),
        ):
            with self.subTest(new=new):
                path.write_text(original.replace(old, new))
                with self.assertRaises(ValueError):
                    self.audit()

    def test_missing_public_runtime_dependency_cannot_hide_behind_source_ci(self):
        path = self.root / "devtools/conda-envs/production_env.yaml"
        path.write_text(path.read_text().replace("- depdigest\n", ""))
        with self.assertRaisesRegex(ValueError, "production_env.yaml.*depdigest"):
            self.audit()

    def test_changed_git_input_requires_reinspection(self):
        path = self.root / "devtools/requirements/controlled_suite_dependencies.txt"
        path.write_text(
            path.read_text().replace("3825c741ee08d2cb0b6c2398337f368a6875dd96", "main")
        )
        with self.assertRaisesRegex(ValueError, "source input changed"):
            self.audit()

    def test_unreviewed_scientific_workflow_change_is_rejected(self):
        path = self.root / ".github/workflows/CI.yaml"
        path.write_text(
            path.read_text().replace(
                "controlled_suite_dependencies_py314.txt", "unreviewed_sources.txt"
            )
        )
        with self.assertRaisesRegex(ValueError, "reviewed workflow changed"):
            self.audit()

    def test_wrong_source_pin_and_overlay_are_rejected(self):
        path = self.root / "devtools/dependency_routes.toml"
        original = path.read_text()
        for changed in [
            original.replace("3825c741ee08d2cb0b6c2398337f368a6875dd96", "a" * 40),
            original.replace(
                'overlays = ["pyunitwizard", "molsysmt"]', "overlays = []"
            ),
        ]:
            path.write_text(changed)
            with self.subTest(changed=changed[:30]), self.assertRaises(ValueError):
                self.audit()

    def test_actual_primary_editables_cannot_be_mistaken_for_selected_git_pins(self):
        class Distribution:
            version = "1.0.0"

            def read_text(self, name):
                return json.dumps(
                    {"url": "file:///unrelated/source", "dir_info": {"editable": True}}
                )

        with self.assertRaisesRegex(ValueError, "reviewed root Git"):
            self.audit(
                context="ci-3.14",
                check_installed=True,
                python_version="3.14.7",
                distribution_for=lambda name: Distribution(),
            )

    def test_exact_candidate_science_jobs_require_executed_installed_preflight(self):
        for name, steps in self.plan["gate_jobs"][".github/workflows/CI.yaml"].items():
            if name.startswith("Test on "):
                self.assertIn(
                    "Check dependency routes and installed Git context", steps
                )
        data = fixtures.yaml.safe_load(
            (fixtures.ROOT / ".github/workflows/CI.yaml").read_text()
        )
        steps = data["jobs"]["test-linux"]["steps"]
        self.assertEqual(steps, data["jobs"]["test-macos"]["steps"])
        names = [s.get("name") for s in steps]
        self.assertLess(
            names.index("Check dependency routes and installed Git context"),
            names.index("Run tests"),
        )
        run = next(
            s["run"]
            for s in steps
            if s.get("name") == "Install isolated dependency-check tools"
        )
        self.assertIn("--target .molsyssuite-tools", run)


if __name__ == "__main__":
    unittest.main()
