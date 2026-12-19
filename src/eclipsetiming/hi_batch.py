"""Retrieve or register the windows in the STEREO search plan, one at a time."""

import argparse
import http.client
from contextlib import closing
from datetime import date, timedelta

from .core import table
from .hi_fetch import STORE, behind_connection, fetch, fetch_behind, listing, near, position
from .hi_stars import WORK, run


def dates(r):
    first = date.fromisoformat(r.start)
    return [(first + timedelta(days=j)).strftime("%Y%m%d") for j in range(r.days)]


def windows(subset=()):
    plan = table("hi-windows")
    if set(subset) - set(plan.visit):
        raise ValueError("Unknown observing season")
    if subset:
        plan = plan[plan.visit.isin(subset)]
    return plan.itertuples(index=False)


def main(action, subset):
    with closing(behind_connection()) as connection:
        run_selected(action, subset, connection)


def run_selected(action, subset, connection):
    errors = []
    for rec in windows(subset):
        print(rec.visit, rec.start, flush=True)
        if action == "daily":
            for day in dates(rec):
                print(rec.visit, day, flush=True)
                try:
                    if rec.side == "b":
                        near()
                        position(rec.side, int(day[:4]))
                        fetch_behind(day, connection)
                    else:
                        fetch(rec.side, date.fromisoformat(day).isoformat(), 1)
                    names = listing(day, rec.side)
                    complete = sum(
                        (STORE / "cut" / (f[:-4] + ".npz")).exists()
                        != (STORE / "outside" / (f[:-4] + ".hdr")).exists()
                        for f in names
                    )
                    if complete != len(names):
                        raise ValueError("Incomplete day")
                    print("Checked", rec.visit, day, complete, flush=True)
                except (RuntimeError, OSError, KeyError, ValueError, http.client.HTTPException) as ex:
                    print("Error", rec.visit, day, str(ex)[:160], flush=True)
                    errors.append(rec.visit + "/" + day)
            continue
        try:
            if action == "fetch":
                fetch(rec.side, rec.start, rec.days)
            elif action == "register":
                run(rec.side, dates(rec), WORK / (rec.visit + "-pos.csv"))
        except (RuntimeError, OSError, KeyError, ValueError) as ex:
            print("Error", rec.visit, str(ex)[:180], flush=True)
            errors.append(rec.visit)
    if errors:
        raise RuntimeError("Check visits " + " ".join(errors))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["fetch", "daily", "register"])
    parser.add_argument("visits", nargs="*")
    args = parser.parse_args()
    main(args.stage, args.visits)
