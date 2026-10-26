FROM python:3.12-slim-bookworm
RUN pip install --no-cache-dir numpy==2.3.2 scipy==1.16.1 mpmath==1.3.0
WORKDIR /app
COPY cfdim.py /app/cfdim.py
COPY cfengine /app/cfengine
