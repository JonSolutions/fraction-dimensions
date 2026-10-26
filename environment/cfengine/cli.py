import json, sys
from .solver import solve_case, log_rho

def one(req):
    if isinstance(req, dict) and "case" in req and "pressure_at" in req:
        return {"log_rho": [f"{log_rho(req['case'], float(s)):.15f}" for s in req["pressure_at"]]}
    return solve_case(req)

def main():
    data=json.load(sys.stdin)
    ans=[one(x) for x in data] if isinstance(data,list) else one(data)
    json.dump(ans,sys.stdout,separators=(",",":"));sys.stdout.write("\n")
