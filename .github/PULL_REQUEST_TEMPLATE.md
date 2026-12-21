## Summary

<!-- What does this PR change and why? -->

## Related issue

<!-- Fixes #N / Refs #N, or state "none" -->

## Changes

<!-- Bullet list of the substantive changes (rules, scripts, API, UI, docs) -->

## Checklist

- [ ] Changes follow the module standards (`docs/MODULE_STANDARDS.md`)
- [ ] Shell rules use `set -euo pipefail`, write redirects (`>`), and a `log:` directive
- [ ] Tests follow `docs/TESTING.md`: a regression test that fails without the fix; results changes checked on `tests/testing_data` (`make test-backend`, `make test-e2e`)
- [ ] Lint passes (`make lint-backend`, `make lint-frontend`)
- [ ] Documentation updated if config keys, modules, or UI changed
