#!/bin/sh
set -eu
rm -rf /app/cfengine
cp -R /solution/cfengine /app/cfengine
cp /solution/cfdim.py /app/cfdim.py
chmod 755 /app/cfdim.py
