"""Launch the TransMeth app in the browser: python -m transmeth.app"""
import subprocess
import sys
from pathlib import Path


def main() -> int:
    app = Path(__file__).with_name("streamlit_app.py")
    try:
        import streamlit  # noqa: F401
    except ImportError:
        sys.exit('The app needs extra packages: pip install "transmeth[app]"')
    return subprocess.call([sys.executable, "-m", "streamlit", "run", str(app), *sys.argv[1:]])


if __name__ == "__main__":
    sys.exit(main())
