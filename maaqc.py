"""Root shim: keeps `python maaqc.py <sub>` working with nothing installed.
The real package lives in src/maaqc/."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))

if __name__ == "__main__":
    import maaqc.cli
    sys.exit(maaqc.cli.main())
elif __name__ == "maaqc":
    # Imported as `maaqc` with the repo root on sys.path (e.g. `python -c
    # "import maaqc"` run from here, or pytest without pythonpath=["src"]):
    # hand over to the real package instead of shadowing it with this shim.
    del sys.modules[__name__]
    import maaqc
    sys.modules[__name__] = maaqc
