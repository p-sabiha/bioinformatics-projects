"""Smoke-test all interactive views using the checked-in results, offline."""

from pathlib import Path
from streamlit.testing.v1 import AppTest


def test_each_study_renders():
    app = AppTest.from_file(str(Path(__file__).with_name("explore.py")), default_timeout=45).run()
    assert not app.exception
    assert len(app.radio[0].options) == 6
    for study in app.radio[0].options:
        app.radio[0].set_value(study).run()
        assert not app.exception, study
        assert len(app.dataframe[0].value) > 0
        assert len(app.get("plotly_chart")) == 1
        if app.multiselect:
            selector = app.multiselect[0]
            before = len(app.dataframe[0].value)
            selector.select(selector.options[0]).run()
            assert not app.exception
            assert 0 < len(app.dataframe[0].value) < before


def test_reference_panels_stay_separate():
    app = AppTest.from_file(str(Path(__file__).with_name("explore.py")), default_timeout=45).run()
    app.radio[0].set_value("Variant interpretation").run()
    for option, chrom, total in zip(
        app.selectbox[0].options, [22, 17, 17], [99, 1791, 4242], strict=True
    ):
        app.selectbox[0].select(option).run()
        assert not app.exception
        frame = app.dataframe[0].value
        assert len(frame) == total and frame.chrom.eq(chrom).all()
