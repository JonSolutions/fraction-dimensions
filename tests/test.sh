#!/bin/sh
set -u
mkdir -p /logs/verifier
chown root:root /logs/verifier 2>/dev/null || true
chmod 700 /logs/verifier
chown -R root:root /tests 2>/dev/null || true
chmod -R go-rwx /tests 2>/dev/null || true
reward(){ printf '%s' "$1" > /logs/verifier/reward.txt; }
finish(){ [ -f /logs/verifier/reward.txt ] || reward 0; chmod 755 /logs/verifier 2>/dev/null || true; chmod 644 /logs/verifier/reward.txt /logs/verifier/ctrf.json 2>/dev/null || true; }
trap finish EXIT
cd /tests || exit 0
python3 -m pytest -x -q -p no:cacheprovider --ctrf /logs/verifier/ctrf.json /tests/test_engine.py > /logs/verifier/pytest_output.log 2>&1
[ "$?" -eq 0 ] && reward 1 || reward 0
exit 0
