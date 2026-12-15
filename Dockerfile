# Reproducible runtime for SushanAIDD (AutoDock Vina 1.2.5 + RDKit + Open Babel).
# Build:  docker build -t sushanaidd:1.0.0 .
# Smoke:  docker run --rm sushanaidd:1.0.0 python -m pytest -q "Molecular Docking/modules/docking/tests"
FROM python:3.10-slim

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

RUN apt-get update && apt-get install -y --no-install-recommends \
        openbabel \
        libboost-program-options-dev \
        ca-certificates \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/sushanaidd

COPY requirements.txt ./
RUN pip install --no-cache-dir -r requirements.txt \
    && pip install --no-cache-dir "vina==1.2.5"

COPY . .

# Fail fast if the scientific stack did not resolve.
RUN python -c "import rdkit, vina, meeko; print('rdkit', rdkit.__version__); print('vina ok')"

CMD ["python", "-m", "pytest", "-q", "Molecular Docking/modules/docking/tests"]
