"""Run a single Julia worker, checking its saved blocks and refreshing figures."""
from datetime import datetime
import fcntl
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import traceback

from signals import OUT, prepare

HERE = Path(__file__).resolve().parent
LOCK = OUT / "monitor.pid"
LOG = OUT / "monitor.log"


def report(message):
    print(datetime.now().isoformat(timespec="seconds"), message, flush=True)


def snapshot():
    from analyze import analyze
    from verify import verify
    from plot import render
    analyze()
    done = verify(partial=True, audit=None) == 600  # Resolved and skipped are both terminal.
    render(OUT, final=done)
    return done


def supervise():
    julia = shutil.which("julia")
    if not julia:
        raise RuntimeError("Julia executable unavailable")
    with LOCK.open("a+") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        lock.seek(0)
        lock.truncate()
        lock.write(f"{os.getpid()}\n")
        lock.flush()
        if (OUT / "PAUSE").exists():
            raise RuntimeError("PAUSE is present. Move it before resuming.")
        prepare()
        report("Starting ordinary trajectory grid")
        with (OUT / "run.log").open("ab") as log:
            worker = subprocess.Popen([julia, "--startup-file=no", "--threads", "6",
                                       HERE / "run.jl", "--all"], stdout=log, stderr=subprocess.STDOUT,
                                      cwd=HERE, stdin=subprocess.DEVNULL)
        report(f"Julia PID {worker.pid}")
        last_update = time.monotonic()
        prev_size = -1
        while True:
            try:
                code = worker.wait(timeout=60)
            except subprocess.TimeoutExpired:
                code = None
            size = (OUT / "run.log").stat().st_size
            if size != prev_size:
                prev_size, last_update = size, time.monotonic()
            elif time.monotonic()-last_update > 300:
                report("Warning: no new Julia progress for over 5 minutes. Inspect run.log.")
            try:
                if (OUT / "version.txt").is_file():
                    done = snapshot()
                else:
                    done = False
            except Exception:
                traceback.print_exc()
                done = False
            if code is not None:
                if code != 0:
                    raise RuntimeError(f"Julia stopped with code {code}. Inspect run.log before resuming.")
                if not done and not (OUT / "PAUSE").exists():
                    raise RuntimeError("Julia finished without a verified final grid")
                report("Complete" if done else "Paused")
                break
            usage = ""
            try:
                cpu, rss = subprocess.check_output(
                    ["ps", "-p", str(worker.pid), "-o", "%cpu=", "-o", "rss="],
                    text=True, stderr=subprocess.DEVNULL, timeout=5).split()
                usage = f", CPU {cpu}%, RSS {int(rss)/1024:.0f} MiB"
            except (ValueError, OSError, subprocess.SubprocessError):
                pass
            report(f"Worker active{usage}")
        lock.truncate(0)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if sys.argv[1:] == ["--start"]:
        if (OUT / "PAUSE").exists():
            raise RuntimeError("PAUSE is present. Move it before resuming.")
        with LOCK.open("a+") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with LOG.open("ab") as log:
            # Continue under uv after the launching terminal exits.
            proc = subprocess.Popen(["uv", "run", "--locked", "--no-sync", "python", "-u",
                                     HERE / "monitor.py", "--foreground"],
                                    cwd=HERE.parent, start_new_session=True, stdin=subprocess.DEVNULL,
                                    stdout=log, stderr=subprocess.STDOUT)
        print(f"Started monitor launcher {proc.pid}, see {LOG}")
    elif sys.argv[1:] == ["--foreground"]:
        supervise()
    else:
        raise SystemExit("Use --start for a background run or --foreground to stay attached")


if __name__ == "__main__":
    main()
