FROM python:3.12-slim-bookworm

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    PIP_NO_CACHE_DIR=1

WORKDIR /app

# Install dependencies separately so Docker can reuse this layer when only
# application code or bundled data changes.
COPY requirements.txt ./
RUN python -m pip install -r requirements.txt

# Run the public web process without root privileges. The application also
# refreshes snapshots under /app/data, so the runtime user owns the copy.
RUN addgroup --system app \
    && adduser --system --ingroup app app
COPY --chown=app:app . .

USER app

# Railway supplies PORT at runtime. 8080 keeps the image convenient elsewhere.
EXPOSE 8080

HEALTHCHECK --interval=30s --timeout=5s --start-period=20s --retries=3 \
    CMD ["python", "-c", "import os, urllib.request; urllib.request.urlopen(f\"http://127.0.0.1:{os.getenv('PORT', '8080')}/health\", timeout=3)"]

CMD ["sh", "-c", "exec python -m waitress --listen=0.0.0.0:${PORT:-8080} --threads=${WAITRESS_THREADS:-4} app:server"]
