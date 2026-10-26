FROM python:3.12-slim-bookworm
RUN pip install --no-cache-dir numpy==2.3.2 scipy==1.16.1 mpmath==1.3.0 pytest==8.4.1 pytest-json-ctrf==0.3.5
COPY test_engine.py /tests/test_engine.py
COPY corpus.json /tests/corpus.json
COPY pressure_calibration.json /tests/pressure_calibration.json
COPY test.sh /tests/test.sh
WORKDIR /tests
