"""Exercise the catalog download handler without a running MongoDB server."""

import datetime
import io
import tempfile
from types import SimpleNamespace
from unittest.mock import Mock

import astropy.io.fits as fits
from astropy.table import Table
import cherrypy
import pytest

from sourcery.sourceBrowser import SourceBrowser


@pytest.fixture
def browser(tmp_path, monkeypatch):
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path))
    monkeypatch.setattr(cherrypy, "session", {"_sourcery_username": "user"}, raising=False)
    monkeypatch.setattr(cherrypy, "response", SimpleNamespace(headers={}))

    browser = SourceBrowser.__new__(SourceBrowser)
    browser.cacheDir = str(tmp_path)
    browser.configDict = {
        "catalogDownloadFileName": "test",
        "catalogDownloadMinimalColumns": ["name", "RADeg", "decDeg"],
        "fields": [],
    }
    browser.usersDict = {"user": {"hiddenConstraints": "private = 1"}}
    browser.getFieldNamesAndTypes = Mock(return_value=([], [], []))
    browser.runQuery = Mock(return_value=([{"sourceryID": "A"}], 1))
    catalog = Table({
        "sourceryID": ["A"], "name": ["M31"], "RADeg": [10.68],
        "decDeg": [41.27], "flux": [12.0],
    })
    catalog.write(tmp_path / "test_xMatchedTable.fits")
    return browser


@pytest.mark.parametrize(
    "format_,minimal",
    [("cat", "false"), ("fits", "false"), ("fits", "true"), ("reg", "false")],
)
def test_query_headers(browser, format_, minimal):
    constraints = "flux > 10 and\n" + " or ".join("name = 'M%d'" % i for i in range(30, 40))
    query = ("10.68", "41.27", "5", constraints)
    before = datetime.datetime.now(datetime.timezone.utc).replace(microsecond=0)
    with browser.downloadCatalog(*query, fileFormat=format_, minimalColumnSet=minimal) as stream:
        content = stream.read()
    browser.runQuery.assert_called_once_with(*query)
    assert b"private" not in content

    if format_ == "fits":
        with fits.open(io.BytesIO(content)) as hdus:
            hdus.verify("exception")
            header = hdus[1].header
            assert hdus[1].data["name"].tolist() == ["M31"]
            assert ("flux" in hdus[1].columns.names) == (minimal == "false")
    else:
        lines = content.decode().splitlines()
        header = dict(line[2:].split(" = ", 1) for line in lines if line.startswith("# ") and " = " in line)
        if format_ == "cat":
            assert list(Table.read(lines, format="ascii.basic")["name"]) == ["M31"]
        else:
            assert lines[0].startswith("# DS9")
            assert any(line.startswith("global ") for line in lines)
            assert lines[-1].startswith("fk5;point(10.680000,41.270000)")

    assert header["QRA_DEG"] == "10.68"
    assert header["QDEC_DEG"] == "41.27"
    assert header["QBOX_AM"] == "5"
    assert header["QOTHER"] == constraints.replace("\n", " ")
    timestamp = datetime.datetime.strptime(header["DL_UTC"], "%Y-%m-%dT%H:%M:%SZ")
    assert before <= timestamp.replace(tzinfo=datetime.timezone.utc) <= datetime.datetime.now(datetime.timezone.utc)


def test_default_query(browser):
    with browser.downloadCatalog(fileFormat="fits") as stream:
        header = fits.getheader(stream, 1)
    assert header["QRA_DEG"] == "0:360"
    assert header["QDEC_DEG"] == "-90:90"
    assert header["QBOX_AM"] == header["QOTHER"] == ""
