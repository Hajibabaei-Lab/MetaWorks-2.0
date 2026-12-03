.PHONY: dev dev-backend dev-frontend install install-frontend test test-backend test-e2e test-frontend lint lint-backend lint-frontend build

dev-backend:
	uvicorn api.main:app --host 0.0.0.0 --port 8000 --reload

dev-frontend:
	cd frontend && npm run dev

dev:
	@echo "Starting backend and frontend..."
	@$(MAKE) dev-backend & $(MAKE) dev-frontend

install-frontend:
	cd frontend && npm ci

install: install-frontend

test-backend:
	PYTHONPATH=$(PWD) pytest -v

test-e2e:
	METAWORKS_RUN_E2E=1 PYTHONPATH=$(PWD) pytest -v tests/test_workflow_e2e.py

test-frontend:
	cd frontend && npm run test

test: test-backend test-frontend

lint-backend:
	ruff check .

lint-frontend:
	cd frontend && npx vue-tsc --noEmit

lint: lint-backend lint-frontend

build:
	cd frontend && npm run build
