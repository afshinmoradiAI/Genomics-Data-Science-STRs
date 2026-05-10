FROM python:3.10-slim

WORKDIR /str-app

RUN apt-get update && apt-get install -y --no-install-recommends \
        gcc \
        zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY src/        ./src/
COPY app/        ./app/
COPY main.py     .

VOLUME ["/data"]
WORKDIR /data

ENV PYTHONUNBUFFERED=1
ENV PYTHONPATH=/str-app

CMD ["python", "/str-app/app/form.py"]
