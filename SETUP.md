# Setup

Create an environment with a dependency manager.

## Get source code
Use git to download scripts.

0. Clone repository (and change directory):
    ```bash
    git clone git@github.com:sofiathelima/HPmodel.git
    cd HPmodel
    ```

## Environment

Use `uv` (recommended) to install dependencies.

1. Install [uv](https://docs.astral.sh/uv/) Python package manager (recommended):
    ```bash
    curl -LsSf https://astral.sh/uv/install.sh | sh
    ```
2. Install the project dependencies:
    ```bash
    uv sync
    ```

### First time setup

Initialize the project:
```bash
uv init --description "hp model simulation"
```
- This generates the `pyproject.toml` and `.python-version` files.

Add dependencies:
```
uv add prody matplotlib pandas seaborn
```
- This generates the `.venv` directory and `uv.lock` file.