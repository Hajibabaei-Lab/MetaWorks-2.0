# Classification rule selector
# Chooses a single classifier backend per run.
# Uses shared helpers from rules/common.smk.

CLASSIFICATION_CONFIG = get_module_config(config, "classification")

# Removed settings (#23): neither setting ever changed results. results.csv reports
# every rank with its confidence, and cutoffs are applied downstream, as in v1.
_sintax_config = CLASSIFICATION_CONFIG.get("sintax") or {}
for _key, _value in (
    ("classification.min_confidence", CLASSIFICATION_CONFIG.get("min_confidence")),
    ("classification.sintax.cutoff", _sintax_config.get("cutoff") if isinstance(_sintax_config, dict) else None),
):
    if _value is not None:
        print(
            f"WARNING: {_key} ({_value}) is no longer used and has been removed (#23). "
            "It never changed results: results.csv reports every rank with its "
            "confidence, so apply cutoffs to those columns.",
            file=sys.stderr,
        )

engine = get_classification_engine(config)

if engine == "rdp":
    include: "rdp_classifier.smk"
elif engine == "sintax":
    include: "sintax_classifier.smk"
else:
    raise ValueError(
        f"Unknown classification engine={engine!r}. Supported engines: rdp, sintax"
    )
