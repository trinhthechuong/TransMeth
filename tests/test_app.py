from pathlib import Path

import pytest

pytest.importorskip("streamlit")
from streamlit.testing.v1 import AppTest  # noqa: E402

APP = str(Path(__file__).parents[1] / "src" / "transmeth" / "app" / "streamlit_app.py")


@pytest.mark.parametrize("model", ["RNA expression", "DNA methylation"])
def test_example_data_runs(model):
    at = AppTest.from_file(APP, default_timeout=120).run()
    at.segmented_control(key="model").set_value(model).run()
    at.segmented_control(key="source").set_value("Example data").run()
    at.button(key="run").click().run()
    assert not at.exception and not at.error
    assert sum(int(m.value) for m in at.metric) == 20
    assert any(h.value == "Quality report" for h in at.header)
    assert any("20 tumors detected" in c.value for c in at.caption)


def test_upload_prompt_without_data():
    at = AppTest.from_file(APP, default_timeout=60).run()
    assert not at.exception
    assert any("Upload a table" in c.value for c in at.caption)
