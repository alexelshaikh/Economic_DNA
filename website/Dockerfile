FROM python:3.13-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    MPLCONFIGDIR=/tmp/matplotlib \
    OPENBLAS_NUM_THREADS=1 \
    OMP_NUM_THREADS=1 \
    STREAMLIT_SERVER_FILE_WATCHER_TYPE=none \
    STREAMLIT_SERVER_ENABLE_WEBSOCKET_COMPRESSION=true

WORKDIR /app

COPY website/requirements.txt ./website/requirements.txt
RUN pip install --no-cache-dir -r website/requirements.txt

COPY assumptions.yaml ./
COPY website/app.py ./website/app.py
COPY website/assets ./website/assets
COPY economic_dna ./economic_dna
COPY website/config.toml ./.streamlit/config.toml
COPY data ./data

RUN useradd --create-home appuser && chown -R appuser:appuser /app
USER appuser

EXPOSE 8501
HEALTHCHECK --interval=30s --timeout=5s --start-period=20s --retries=3 \
    CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8501/_stcore/health', timeout=3)"

CMD ["streamlit", "run", "website/app.py", "--server.address=0.0.0.0", "--server.port=8501"]
