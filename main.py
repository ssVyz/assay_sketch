"""Entry point: launch the assay-sketch Streamlit GUI (`uv run main.py`)."""

import sys
from pathlib import Path


def main() -> None:
    from streamlit.web import cli as stcli

    app = Path(__file__).parent / "src" / "assay_sketch" / "app.py"
    sys.argv = ["streamlit", "run", str(app)]
    sys.exit(stcli.main())


if __name__ == "__main__":
    main()
