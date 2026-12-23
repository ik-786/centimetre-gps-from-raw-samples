"""Runs the candidate program with nothing but the recordings, the standard library and numpy.

    python -I sandbox.py /app/baseline.py CASE_DIR OUTPUT.json

The program may read its own file and the recordings and write into the working
directory. Other files, other packages, processes, native libraries and the
network are refused, so neither the verifier's files nor an existing GPS
receiver can do the work.
"""

import os
import runpy
import sys
import sysconfig

BLOCKED = ("subprocess.Popen", "os.system", "os.exec", "os.posix_spawn", "os.spawn", "os.fork", "pty.spawn",
           "ctypes.dlopen", "socket.connect", "socket.bind")


def main():
    target, case, output = (os.path.realpath(a) for a in sys.argv[1:4])
    sys.argv = [target, case, output]
    import numpy
    import numpy.fft  # noqa: F401  (loaded before the hook, as are the native libraries behind them)
    import numpy.linalg  # noqa: F401
    import numpy.random  # noqa: F401

    stdlib = [os.path.realpath(sysconfig.get_paths()[k]) for k in ("stdlib", "platstdlib")]
    package = os.path.realpath(os.path.dirname(numpy.__file__))
    scratch = os.path.realpath(os.getcwd())

    def inside(path, folder):
        return path == folder or path.startswith(folder + os.sep)

    def allowed(path, writing):
        if inside(path, scratch) or path == output:
            return True
        if writing:
            return False
        if path == target or inside(path, case) or inside(path, package) or inside(path, package + ".libs"):
            return True
        if any(inside(path, s) for s in stdlib):
            return not {"site-packages", "dist-packages"} & set(path.split(os.sep))
        return path.startswith(("/proc/", "/sys/", "/dev/", "/etc/", "/usr/share/zoneinfo"))

    def hook(event, args):
        if event.startswith(BLOCKED):
            raise PermissionError(f"not allowed while grading: {event}")
        if event == "open" and isinstance(args[0], (str, bytes, os.PathLike)):
            path = os.path.realpath(os.fsdecode(args[0]))
            writing = bool((args[2] or 0) & (os.O_WRONLY | os.O_RDWR | os.O_CREAT))
            if not allowed(path, writing):
                raise PermissionError(f"not allowed while grading: open {path}")

    sys.path[:] = [p for p in sys.path if os.path.realpath(p) in stdlib or "lib-dynload" in p or p.endswith(".zip")]
    sys.addaudithook(hook)
    runpy.run_path(target, run_name="__main__")


if __name__ == "__main__":
    main()
