import json
from xml.etree import ElementTree

import pytest

from patinir.explorer import render


def locus(strand):
    return {
        "gene": "Abc",
        "chrom": "chr2",
        "strand": strand,
        "genome": "tiny",
        "tss": 2000,
        "context": [-40, 100],
        "panels": [(-20, 40), (60, 90)],
        "pieces": [
            {"from": offset, "to": offset + 8, "letters": "ACGTACGT", "panel": panel}
            for offset, panel in [(-12, 0), (12, 0), (68, 1)]
        ],
        "genes": [],
        "regions": [],
        "sites": [],
        "logos": [],
        "tracks": [],
    }


@pytest.mark.parametrize("strand", [-1, 1])
def test_export(tmp_path, strand):
    m = locus(strand)
    m["regions"] = [{"name": "</script>", "a": -13, "b": -2, "label": "first"}]
    figure = render(m, sequence="ACGT" * 35, title="x</title>", theme={"window_colors": {1: "#774433"}})
    figure.save(tmp_path / "view.html")
    page = (tmp_path / "view.html").read_text()
    assert figure.svg in page and "x&lt;/title&gt;" in page and "#774433" in figure.svg
    ElementTree.fromstring(figure.svg)
    data = json.loads(page.split('id="data">')[1].split("</script>")[0])
    assert data["strand"] == strand and len(data["rows"]) == 3
    assert [q["panel"] for q in data["details"]] == [0, 0, 1]
    assert data["details"][0]["id"] == "</script>"
    a, b = data["peaks"]
    assert a["x2"] - a["x"] == pytest.approx(2 * (b["x2"] - b["x"]))


def test_profiles():
    m = locus(1)
    pairs = [[0] * 12, [1] * 12]
    profiles = {
        "rows": ["later"],
        "labels": ["A", "B"],
        "title": "Cuts",
        "limit": 1,
        "data": {
            str(i + 1): {"a": p["from"] - 2, "b": p["to"] + 2, "profile": pairs, "counts": pairs}
            for i, p in enumerate(m["pieces"])
        },
    }
    options = {
        "profiles": profiles,
        "sequence": "ACGT" * 35,
        "conservation": {"scores": [None, 1] * 70, "bin": 5, "name": "Score", "label": "Test"},
    }
    fig = render(m, **options)
    assert len(fig.layout["rows"]) == 4
    assert fig.layout["details"][1]["counts"] == pairs
    profiles["data"]["2"]["counts"] = [[1], [2]]
    with pytest.raises(ValueError, match="counts"):
        render(m, **options)
    with pytest.raises(ValueError, match="DNA"):
        render(m, sequence="G" * 140)
    m["panels"][1] = (30, 90)
    with pytest.raises(ValueError, match="disjoint"):
        render(m, sequence="ACGT" * 35)


def test_gene_lanes():
    from patinir.explorer import _gene_rows

    genes = [
        {"name": name, "opened": i == 0, "a": a, "b": b, "forward": i % 2 == 0}
        for i, (name, a, b) in enumerate(
            [("Target", 0, 200), ("Antisense", 180, 260), ("Nearby", 261, 270), ("Far", 600, 800)]
        )
    ]
    for detail in (False, True):
        rows = {g["name"]: row for g, row, _, _ in _gene_rows(genes, lambda x: x, 0, 850, detail=detail)}
        assert rows["Target"] == rows["Far"] == 0
        assert rows["Antisense"] != rows["Target"]
        assert rows["Antisense"] != rows["Nearby"]


def test_scale_choices():
    import base64

    import numpy as np

    from patinir.explorer import _axis_fraction

    def pack(numbers):
        return base64.b64encode(np.array(numbers, dtype="<f4")).decode()

    m = locus(1)
    m["tracks"] = [
        {
            "id": "signal",
            "groups": [{"id": "a"}, {"id": "b"}],
            "panels": [{"at": pack([a, b]), "open": pack([0, 1, 1, 2]), "n": 2} for a, b in m["panels"]],
        }
    ]
    row = {
        "track": "signal",
        "groups": ["a", "b"],
        "title": "Signal",
        "labels": ["A", "B"],
        "scales": {
            "Local": {"local": True, "limits": [2, 4]},
            "Shared": {"limits": [4], "symlog": 0.5, "ticks": [1]},
        },
    }
    fig = render(m, sequence="ACGT" * 35, comparisons=[row])
    assert fig.layout["modes"] == ["Local", "Shared"]
    assert 'data-variant="1"' in fig.html and 'data-variant="1"' not in fig.svg
    assert "0–2" in fig.svg and "0–4" in fig.svg
    # The local scale label shares the panel with the full-height profile.
    # A peak at the left edge moves the label to the opposite corner.
    panel = m["tracks"][0]["panels"][0]
    panel.update(at=pack([-20, 0, 40]), open=pack([2, 1, 1, 1, 0, 0]), n=3)
    compact = render(m, sequence="ACGT" * 35, comparisons=[row])
    root = ElementTree.fromstring(compact.svg)
    label = next(t for t in root.iter() if t.text == "0–2")
    assert label.get("text-anchor") == "end"
    assert compact.layout["height"] == fig.layout["height"]
    assert _axis_fraction(1, 4) == 0.25
    assert _axis_fraction(1, 4, 0.5) == pytest.approx(0.5)
    assert _axis_fraction(-1, 4, 0.5) == pytest.approx(-0.5)
    row["scales"]["Shared"]["symlog"] = 0
    with pytest.raises(ValueError, match="symlog"):
        render(m, sequence="ACGT" * 35, comparisons=[row])
    row["scales"]["Shared"] = {"limits": [1]}
    with pytest.raises(ValueError, match="Increase limit"):
        render(m, sequence="ACGT" * 35, comparisons=[row])
