PYTHON_SYS ?= python3
VENV       := .venv
PYTHON     := $(VENV)/bin/python
STREAMLIT  := $(VENV)/bin/streamlit
PORT       ?= 8501

.PHONY: setup pipeline dashboard clean

## Install all dependencies into a local virtual environment
setup: $(VENV)/.installed

$(VENV)/.installed: requirements.txt
	$(PYTHON_SYS) -m venv $(VENV)
	$(PYTHON) -m pip install --upgrade pip
	$(PYTHON) -m pip install -r requirements.txt
	touch $@

## Build the SQLite database and run Parts 2-4 (outputs/)
pipeline: setup
	$(PYTHON) load_data.py
	$(PYTHON) analysis.py

## Start the Streamlit dashboard on port $(PORT)
dashboard: setup
	$(STREAMLIT) run dashboard.py \
		--server.headless true \
		--server.address 0.0.0.0 \
		--server.port $(PORT)

## Remove generated database and outputs
clean:
	rm -f cell_counts.db
	rm -rf outputs
