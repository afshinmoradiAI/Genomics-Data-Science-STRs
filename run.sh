#!/bin/bash
echo
echo "============================================================"
echo "  STR Logistic Regression - Launcher"
echo "============================================================"
echo

if docker info > /dev/null 2>&1; then
    echo "[Docker] Starting via container..."
    docker compose run --rm str-app
else
    echo "[Python] Docker not running - starting directly..."
    python3 app/form.py
fi
