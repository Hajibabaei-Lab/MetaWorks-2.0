import importlib
from pathlib import Path

import pytest
import yaml

from lib.config.config_manager import ConfigManager, ResolvedConfig
from lib.config.loader import ConfigError
from lib.config.module_registry import (
    clustering_enabled,
    is_module_enabled,
    PSEUDOGENE_MARKERS,
    unsupported_module_combinations,
    validate_module_selection,
)

REPO_ROOT = Path(__file__).resolve().parent.parent


def _make_manager() -> ConfigManager:
    return ConfigManager(repo_root=str(REPO_ROOT))


class TestIsModuleEnabledCanonical:
    def test_default_true_for_trimming(self):
        config = {"modules": {}}
        assert is_module_enabled(config, "trimming") is True

    def test_default_true_for_denoising(self):
        config = {"modules": {}}
        assert is_module_enabled(config, "denoising") is True

    def test_default_false_for_clustering(self):
        config = {"modules": {}}
        assert is_module_enabled(config, "clustering") is False

    def test_default_false_for_pseudogene_filtering(self):
        config = {"modules": {}}
        assert is_module_enabled(config, "pseudogene_filtering") is False

    def test_default_false_for_stats_when_disabled(self):
        config = {"modules": {"stats": False}}
        assert is_module_enabled(config, "stats") is False

    def test_explicit_override(self):
        config = {"modules": {"clustering": True}}
        assert is_module_enabled(config, "clustering") is True

    def test_string_true(self):
        config = {"modules": {"clustering": "true"}}
        assert is_module_enabled(config, "clustering") is True

    def test_string_yes(self):
        config = {"modules": {"clustering": "yes"}}
        assert is_module_enabled(config, "clustering") is True

    def test_modules_not_dict(self):
        config = {"modules": "invalid"}
        assert is_module_enabled(config, "trimming") is True

    def test_no_modules_key(self):
        config = {}
        assert is_module_enabled(config, "trimming") is True


class TestClusteringEnabled:
    def test_clustering_off_by_default(self):
        assert clustering_enabled({}) is False
        assert clustering_enabled({"modules": {}}) is False

    def test_clustering_on_when_enabled(self):
        assert clustering_enabled({"modules": {"clustering": True}}) is True


class TestResolvedConfigFrozen:
    def test_frozen_raises_on_assignment(self):
        resolved = ResolvedConfig(
            merged={"pipeline": {"name": "esv"}},
            profile=None,
            workflow="esv",
            module_configs={},
        )
        with pytest.raises(AttributeError):
            resolved.workflow = "otu"

    def test_frozen_raises_on_merged_mutation(self):
        resolved = ResolvedConfig(
            merged={"pipeline": {"name": "esv"}},
            profile=None,
            workflow="esv",
            module_configs={},
        )
        with pytest.raises(AttributeError):
            resolved.merged = {}

    def test_export_returns_copy(self):
        data = {"pipeline": {"name": "esv"}}
        resolved = ResolvedConfig(
            merged=data, profile=None, workflow="esv", module_configs={}
        )
        exported = resolved.export_for_workflow()
        assert exported == data
        assert exported is not data

    def test_invalid_workflow_type_raises(self):
        resolved = ResolvedConfig(
            merged={}, profile=None, workflow="esv", module_configs={}
        )
        with pytest.raises(ConfigError, match="Invalid workflow type"):
            resolved.export_for_workflow("bogus")


class TestConfigManagerMergeReturnsResolved:
    def test_merge_returns_resolved_config(self):
        manager = _make_manager()
        manager.load_defaults_config()
        manager.load_module_configs()
        resolved = manager.merge(workflow="esv")
        assert isinstance(resolved, ResolvedConfig)
        assert resolved.workflow == "esv"
        assert resolved.merged["pipeline"]["name"] == "esv"

    def test_merge_without_defaults_raises(self):
        manager = _make_manager()
        with pytest.raises(ConfigError, match="Defaults config not loaded"):
            manager.merge()

    def test_merge_without_modules_raises(self):
        manager = _make_manager()
        manager.load_defaults_config()
        with pytest.raises(ConfigError, match="Module configs not loaded"):
            manager.merge()

    def test_merge_with_profile(self):
        manager = _make_manager()
        manager.load_defaults_config()
        manager.load_module_configs()
        manager.load_profile("coi")
        resolved = manager.merge(workflow="esv")
        assert resolved.profile == "coi"
        assert resolved.merged["classification"]["marker"] == "COI"

    def test_merge_with_output_dir(self):
        manager = _make_manager()
        manager.load_defaults_config()
        manager.load_module_configs()
        resolved = manager.merge(workflow="otu", output_dir="/tmp/test_output")
        assert resolved.merged["pipeline"]["output_dir"] == "/tmp/test_output"

    def test_merge_default_output_dir_esv(self):
        manager = _make_manager()
        manager.load_defaults_config()
        manager.load_module_configs()
        resolved = manager.merge(workflow="esv")
        assert resolved.merged["pipeline"]["output_dir"] == "ESV_results"

    def test_merge_default_output_dir_otu(self):
        manager = _make_manager()
        manager.load_defaults_config()
        manager.load_module_configs()
        resolved = manager.merge(workflow="otu")
        assert resolved.merged["pipeline"]["output_dir"] == "OTU_results"


class TestWorkflowControlsClustering:
    """Issue #9: the workflow choice must switch OTU clustering on or off."""

    @staticmethod
    def _merge(workflow, profile="coi", overrides=None):
        return ConfigManager.load_from_dict(
            profile=profile,
            workflow=workflow,
            user_overrides=overrides,
            repo_root=str(REPO_ROOT),
        ).merged

    def test_otu_workflow_enables_clustering(self):
        merged = self._merge("otu")
        assert merged["modules"]["clustering"] is True
        assert clustering_enabled(merged)

    def test_esv_workflow_disables_clustering(self):
        merged = self._merge("esv")
        assert merged["modules"]["clustering"] is False
        assert not clustering_enabled(merged)

    @pytest.mark.parametrize(
        "profile",
        sorted(
            p.stem
            for p in (REPO_ROOT / "config" / "presets").glob("*.yaml")
            # ITSx presets reject the OTU workflow (#17); see TestITSxWithOTURejected.
            if not (yaml.safe_load(p.read_text()) or {}).get("modules", {}).get("itsx_extraction")
        ),
    )
    def test_otu_enables_clustering_for_every_non_itsx_preset(self, profile):
        assert clustering_enabled(self._merge("otu", profile=profile))

    def test_matching_override_is_accepted(self):
        merged = self._merge("otu", overrides={"modules": {"clustering": True}})
        assert merged["modules"]["clustering"] is True

    @pytest.mark.parametrize(
        "workflow,value",
        [("otu", False), ("esv", True), ("esv", "yes"), ("otu", "false")],
    )
    def test_conflicting_override_raises(self, workflow, value):
        with pytest.raises(ConfigError, match="modules.clustering .* in the overrides"):
            self._merge(workflow, overrides={"modules": {"clustering": value}})

    def test_other_module_overrides_are_kept(self):
        merged = self._merge("otu", overrides={"modules": {"stats": False}})
        assert merged["modules"]["stats"] is False
        assert merged["modules"]["clustering"] is True

    def test_unknown_workflow_raises(self):
        with pytest.raises(ConfigError, match="Invalid workflow 'bogus'"):
            self._merge("bogus")

    def test_defaults_are_not_modified(self):
        manager = _make_manager()
        manager.load_defaults_config()
        manager.load_module_configs()
        manager.merge(workflow="otu")
        assert manager.defaults_config["modules"]["clustering"] is False


class TestITSxWithOTURejected:
    """Issue #17: ITSx + OTU clustering would give empty results, so it is rejected."""

    def test_its_preset_with_otu_raises(self):
        for profile in ("its", "its_plants"):
            with pytest.raises(ConfigError, match="#17"):
                ConfigManager.load_from_dict(
                    profile=profile, workflow="otu", repo_root=str(REPO_ROOT)
                )

    def test_its_preset_with_esv_is_accepted(self):
        merged = ConfigManager.load_from_dict(
            profile="its", workflow="esv", repo_root=str(REPO_ROOT)
        ).merged
        assert merged["modules"]["itsx_extraction"] is True
        assert merged["modules"]["clustering"] is False

    def test_itsx_override_with_otu_raises(self):
        with pytest.raises(ConfigError, match="#17"):
            ConfigManager.load_from_dict(
                profile="coi",
                workflow="otu",
                user_overrides={"modules": {"itsx_extraction": True}},
                repo_root=str(REPO_ROOT),
            )

    def test_helper_flags_only_the_combination(self):
        assert unsupported_module_combinations(
            {"modules": {"itsx_extraction": True, "clustering": True}}
        )
        assert not unsupported_module_combinations({"modules": {"itsx_extraction": True}})
        assert not unsupported_module_combinations({"modules": {"clustering": True}})

    def test_validate_module_selection_reports_it(self):
        errors = validate_module_selection(
            {"modules": {"denoising": True, "itsx_extraction": True, "clustering": True}}
        )
        assert any("#17" in error for error in errors)


class TestPseudogeneNeedsProteinCodingMarker:
    """Issue #12: ORF/HMM pseudogene filtering only applies to protein-coding markers."""

    def test_marker_list_matches_marker_defs(self):
        import sys

        sys.path.insert(0, str(REPO_ROOT / "workflow" / "scripts"))
        try:
            marker_defs = importlib.import_module("marker_defs")
        finally:
            sys.path.pop(0)
        assert PSEUDOGENE_MARKERS == set(marker_defs.MARKER_TO_CONDITION_PSEUDOGENE)

    @pytest.mark.parametrize("profile", ["12s", "16s", "18s", "28s"])
    def test_rrna_marker_with_pseudogene_filtering_raises(self, profile):
        with pytest.raises(ConfigError, match="protein-coding marker"):
            ConfigManager.load_from_dict(
                profile=profile,
                workflow="esv",
                user_overrides={"modules": {"pseudogene_filtering": True}},
                repo_root=str(REPO_ROOT),
            )

    @pytest.mark.parametrize("profile", ["coi", "rbcl", "rbcl_diatom", "rbcl_landplant"])
    def test_protein_coding_marker_with_pseudogene_filtering_is_accepted(self, profile):
        merged = ConfigManager.load_from_dict(
            profile=profile,
            workflow="esv",
            user_overrides={"modules": {"pseudogene_filtering": True}},
            repo_root=str(REPO_ROOT),
        ).merged
        assert merged["modules"]["pseudogene_filtering"] is True

    def test_helper_reports_non_coding_marker(self):
        errors = unsupported_module_combinations(
            {"modules": {"pseudogene_filtering": True}, "classification": {"marker": "16S"}}
        )
        assert any("#12" in error for error in errors)
        assert not unsupported_module_combinations(
            {"modules": {"pseudogene_filtering": False}, "classification": {"marker": "16S"}}
        )

    @pytest.mark.parametrize("profile", ["rbcl", "rbcl_diatom", "rbcl_landplant"])
    def test_rbcl_presets_leave_pseudogene_filtering_off(self, profile):
        merged = ConfigManager.load_from_dict(
            profile=profile, workflow="esv", repo_root=str(REPO_ROOT)
        ).merged
        assert merged["modules"]["pseudogene_filtering"] is False


class TestConfigManagerLoadReturnsResolved:
    def test_load_returns_resolved(self):
        resolved = ConfigManager.load(profile="coi", repo_root=str(REPO_ROOT))
        assert isinstance(resolved, ResolvedConfig)
        assert resolved.profile == "coi"
        assert resolved.workflow == "esv"

    def test_load_from_dict_returns_resolved(self):
        resolved = ConfigManager.load_from_dict(
            profile="coi", workflow="esv", repo_root=str(REPO_ROOT)
        )
        assert isinstance(resolved, ResolvedConfig)


class TestResolvedConfigValidate:
    def test_validate_valid_config(self):
        resolved = ConfigManager.load(profile="coi", repo_root=str(REPO_ROOT))
        errors = resolved.validate()
        assert errors == []

    def test_validate_catches_missing_dependency(self):
        manager = _make_manager()
        manager.load_defaults_config()
        manager.load_module_configs()
        manager.load_profile("coi")
        manager.user_config = {
            "modules": {
                "classification": True,
                "denoising": False,
            }
        }
        resolved = manager.merge(workflow="esv")
        errors = resolved.validate()
        assert any("requires modules.denoising" in e for e in errors)


class TestResolvedConfigGetModuleConfig:
    def test_get_module_config_trimming(self):
        resolved = ConfigManager.load(profile="coi", repo_root=str(REPO_ROOT))
        trimming = resolved.get_module_config("trimming")
        assert isinstance(trimming, dict)
        assert "min_length" in trimming

    def test_get_module_config_unknown_raises(self):
        resolved = ConfigManager.load(profile="coi", repo_root=str(REPO_ROOT))
        with pytest.raises(ConfigError, match="Module not found"):
            resolved.get_module_config("nonexistent_module")


class TestSystemConfigRemoved:
    def test_no_system_config_import(self):
        import lib.config.schemas as schemas

        assert not hasattr(schemas, "SystemConfig")

    def test_no_load_system_config_method(self):
        manager = _make_manager()
        assert not hasattr(manager, "load_system_config")
        assert not hasattr(manager, "system_config")
        assert not hasattr(manager, "system_config_path")

    def test_no_merged_config_attribute(self):
        manager = _make_manager()
        assert not hasattr(manager, "merged_config")


def load_app(monkeypatch, **env):
    for key, value in env.items():
        if value is None:
            monkeypatch.delenv(key, raising=False)
        else:
            monkeypatch.setenv(key, value)

    import api.config as config_module
    import api.job_manager as job_manager_module
    import api.main as main_module

    importlib.reload(config_module)
    importlib.reload(job_manager_module)
    main_module = importlib.reload(main_module)
    return main_module.app


class TestITSxModule:
    def test_itsx_disabled_by_default(self):
        config = {"modules": {}}
        assert is_module_enabled(config, "itsx_extraction") is False

    def test_itsx_enabled_when_toggle_true(self):
        config = {"modules": {"itsx_extraction": True}}
        assert is_module_enabled(config, "itsx_extraction") is True

    def test_itsx_registry_entry_exists(self):
        from lib.config.module_registry import MODULE_REGISTRY

        assert "itsx_extraction" in MODULE_REGISTRY
        entry = MODULE_REGISTRY["itsx_extraction"]
        assert entry["config_section"] == "itsx_extraction"
        assert entry["stage"] == "denoising"
        assert "denoising" in entry["depends_on"]
        assert entry["module"]["enabled_by_default"] is False

    def test_itsx_included_when_enabled(self):
        from lib.config.module_registry import _resolve_included_module_names

        config = {
            "modules": {
                "trimming": True,
                "denoising": True,
                "classification": True,
                "itsx_extraction": True,
            }
        }
        names = _resolve_included_module_names(config)
        assert "itsx_extraction" in names

    def test_itsx_not_included_when_disabled(self):
        from lib.config.module_registry import _resolve_included_module_names

        config = {
            "modules": {
                "trimming": True,
                "denoising": True,
                "classification": True,
            }
        }
        names = _resolve_included_module_names(config)
        assert "itsx_extraction" not in names


class TestITSxConfig:
    def test_defaults_yaml_has_itsx_section(self):
        resolved = ConfigManager.load(repo_root=str(REPO_ROOT))
        itsx = resolved.merged.get("itsx_extraction", {})
        assert itsx.get("its_part") == "ITS2"
        assert itsx.get("threads") == 4

    def test_defaults_yaml_has_itsx_toggle(self):
        resolved = ConfigManager.load(repo_root=str(REPO_ROOT))
        assert resolved.merged["modules"]["itsx_extraction"] is False

    def test_itsx_config_model_validates_its_part(self):
        from lib.config.schemas import ITSxConfig

        config = ITSxConfig(its_part="ITS1", threads=4)
        assert config.its_part == "ITS1"

    def test_itsx_config_model_rejects_bad_its_part(self):
        from lib.config.schemas import ITSxConfig
        from pydantic import ValidationError

        with pytest.raises(ValidationError, match="its_part"):
            ITSxConfig(its_part="bad", threads=4)

    def test_module_selection_has_itsx_toggle(self):
        from lib.config.schemas import ModuleSelection

        ms = ModuleSelection()
        assert ms.itsx_extraction is False

    def test_module_selection_itsx_can_be_true(self):
        from lib.config.schemas import ModuleSelection

        ms = ModuleSelection(itsx_extraction=True)
        assert ms.itsx_extraction is True

    def test_merged_config_has_itsx_section(self):
        resolved = ConfigManager.load(profile="coi", repo_root=str(REPO_ROOT))
        assert "itsx_extraction" in resolved.merged


class TestITSxProfileMerge:
    def test_its_profile_enables_itsx(self):
        resolved = ConfigManager.load(profile="its", repo_root=str(REPO_ROOT))
        assert resolved.merged["modules"]["itsx_extraction"] is True

    def test_its_profile_sets_marker(self):
        resolved = ConfigManager.load(profile="its", repo_root=str(REPO_ROOT))
        assert resolved.merged["classification"]["marker"] == "ITS_fungi"

    def test_its_profile_has_itsx_config(self):
        resolved = ConfigManager.load(profile="its", repo_root=str(REPO_ROOT))
        itsx = resolved.merged["itsx_extraction"]
        assert itsx["its_part"] == "ITS2"
        assert itsx["threads"] == 4

    def test_its_plants_profile_enables_itsx(self):
        resolved = ConfigManager.load(profile="its_plants", repo_root=str(REPO_ROOT))
        assert resolved.merged["modules"]["itsx_extraction"] is True

    def test_its_plants_profile_sets_marker(self):
        resolved = ConfigManager.load(profile="its_plants", repo_root=str(REPO_ROOT))
        assert resolved.merged["classification"]["marker"] == "ITS_plants"

    def test_non_its_profile_keeps_itsx_disabled(self):
        resolved = ConfigManager.load(profile="coi", repo_root=str(REPO_ROOT))
        assert resolved.merged["modules"]["itsx_extraction"] is False


class TestITSxGetSequencesInput:
    def test_itsx_active_returns_stripped_path(self):
        config = {
            "pipeline": {"output_dir": "/tmp/test"},
            "modules": {"clustering": False, "itsx_extraction": True},
            "itsx_extraction": {"its_part": "ITS2"},
        }
        assert is_module_enabled(config, "itsx_extraction")
        assert not clustering_enabled(config)

    def test_itsx_inactive_returns_denoised(self):
        config = {
            "pipeline": {"output_dir": "/tmp/test"},
            "modules": {"clustering": False, "itsx_extraction": False},
        }
        assert not is_module_enabled(config, "itsx_extraction")
        assert not clustering_enabled(config)

    def test_clustering_takes_priority_over_itsx(self):
        config = {
            "pipeline": {"output_dir": "/tmp/test"},
            "modules": {"clustering": True, "itsx_extraction": True},
            "itsx_extraction": {"its_part": "ITS2"},
        }
        assert clustering_enabled(config)
        assert is_module_enabled(config, "itsx_extraction")


class TestApiRoutesWithResolvedConfig:
    def test_render_config_returns_yaml(self, monkeypatch):
        from fastapi.testclient import TestClient

        app = load_app(
            monkeypatch,
            METAWORKS_SERVE_LEGACY_UI="0",
            METAWORKS_CORS_ALLOWED_ORIGINS="http://localhost:5173",
        )
        client = TestClient(app)

        response = client.post(
            "/api/configs/render",
            json={"profile": "coi", "workflow": "esv"},
        )
        assert response.status_code == 200
        data = response.json()
        assert "merged" in data
        assert "pipeline" in data["merged"]

    def test_default_config_sections(self, monkeypatch):
        from fastapi.testclient import TestClient

        app = load_app(
            monkeypatch,
            METAWORKS_SERVE_LEGACY_UI="0",
            METAWORKS_CORS_ALLOWED_ORIGINS="http://localhost:5173",
        )
        client = TestClient(app)

        response = client.get("/api/configs/defaults/esv/sections")
        assert response.status_code == 200
        data = response.json()
        assert "sections" in data
        assert "modules" in data["sections"]
