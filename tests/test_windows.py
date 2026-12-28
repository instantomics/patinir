import numpy as np
import pytest
from fastapi import HTTPException
from test_patinir import write_twobit

from patinir import Genome, Project, TwoBit, View, peak_extent
from patinir.model import model
from patinir.picture import svg
from patinir.server import figure_model


def test_peak_extent():
    edges = np.arange(0, 5001, 25)
    y = np.zeros((2, len(edges) - 1))
    peak = (2000, 2480)
    y[0, 85:90] = 2
    assert peak_extent(edges, y, peak, threshold=1) == peak
    y[1, 70:100] = 3  # shoulder present in just one group
    assert peak_extent(edges, y, peak, threshold=1) == (1750, 2500)
    y[0, 115:118] = 4
    for profiles in (y, y[::-1], y.max(axis=0)):
        assert peak_extent(edges, profiles, peak, threshold=1, max_gap=375) == (1750, 2950)
        assert peak_extent(edges, profiles, peak, threshold=1, max_gap=374) == (1750, 2500)
    assert peak_extent(edges, y * np.nan, peak, threshold=1) == peak
    assert peak_extent([1, 2, 4], [3, 0], (2, 4), threshold=1) == (2, 4)
    with pytest.raises(ValueError):
        peak_extent(edges[::-1], y, peak, threshold=1)
    with pytest.raises(ValueError):
        peak_extent(edges, y.T, peak, threshold=1)


@pytest.mark.parametrize("strand", [1, -1])
def test_many_windows_and_sequences(tmp_path, strand):
    write_twobit(tmp_path / "tiny.2bit", {"chr1": "ACGT" * 3000})
    genome = Genome("tiny", sequence=TwoBit(tmp_path / "tiny.2bit"))
    v = View("Abc1", chrom="chr1", tss=6000, strand=strand, genome="tiny")
    v.add_track("Signal", np.ones((1, 8000)), groups=["A"], start=2000)
    windows = [(i * 200, i * 200 + 160) for i in range(11)]
    dna = [(a + 20, a + 35) for a, _ in windows]
    dna.insert(1, (80, 95))
    v.figure("all", views=windows, dna=dna)
    v.figure("scaled", views=[(0, 100), (200, 400), (500, 800)], proportional=True)
    saved = v.save("multi", tmp_path)
    p = Project.from_file(saved)
    p.genome = genome
    for n in (6, 7, 11):
        out = figure_model(
            p,
            "Abc1",
            view=";".join(f"{a},{b}" for a, b in windows[:n]),
            dna=";".join(f"{a},{b}" for a, b in dna[: n + 1]),
        )
        assert len(out["panels"]) == n
        assert [(q["from"], q["to"]) for q in out["pieces"]] == dna[: n + 1]
    assert figure_model(p, "Abc1", named="scaled")["proportional"]
    _, scaled = svg(p, "Abc1", figure="scaled", width=900)
    widths = [item["right"] - item["left"] for item in scaled["panels"]]
    np.testing.assert_allclose(widths, np.arange(1, 4) * widths[0], atol=1)
    m = model(p, "Abc1", figure="all")
    assert [q["panel"] for q in m["pieces"]] == [0, *range(11)]
    for q, (a, b) in zip(m["pieces"], dna, strict=True):
        expected = (6000 + a, 6000 + b) if strand == 1 else (6001 - b, 6001 - a)
        assert (q["start"], q["end"]) == expected
        letters = genome.sequence.sequence("chr1", *expected)
        assert q["letters"] == (
            letters if strand == 1 else letters[::-1].translate(str.maketrans("ACGT", "TGCA"))
        )
    vector, layout = svg(p, "Abc1", figure="all", width=480)
    assert len(layout["panels"]) == 11 and len(layout["pieces"]) == 12
    assert layout["width"] > 480 and "Sequence" in vector
    assert [q["panel"] for q in layout["pieces"]] == [0, *range(11)]
    assert all(a["right"] <= b["left"] for a, b in zip(layout["pieces"], layout["pieces"][1:]))
    assert figure_model(p, "Abc1", named="all", dna="none")["pieces"] == []
    with pytest.raises(HTTPException) as err:
        figure_model(p, "Abc1", view=";".join(["0,100"] * 121))
    assert err.value.status_code == 422 and "121" in err.value.detail
