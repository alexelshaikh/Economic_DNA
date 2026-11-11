"""Compatibility entry point for existing native Streamlit installations."""
from pathlib import Path

_app = Path(__file__).resolve().parent / "website" / "app.py"
exec(compile(_app.read_text(encoding="utf-8"), str(_app), "exec"),
     {"__name__": "__main__", "__file__": str(_app)})
