import dataclasses
import io
import json
import sys

import pytest

from tumorkit.intake import dicom, ingest
from tumorkit.model import new_file
from tumorkit.store import Store

pydicom = pytest.importorskip("pydicom")


def dicom_bytes() -> bytes:
    """A small synthetic DICOM file whose header holds a made-up name, id and birth date."""
    ds = pydicom.Dataset()
    ds.PatientName = "Okonkwo^Adaeze"
    ds.PatientID = "MRN-778812"
    ds.PatientBirthDate = "19610723"
    ds.Modality = "MR"
    ds.StudyDate = "20260214"
    ds.StudyDescription = "MRI liver"
    ds.Rows = 4
    ds.Columns = 4
    ds.PixelSpacing = [0.5, 0.5]
    ds.file_meta = pydicom.dataset.FileMetaDataset()
    ds.file_meta.TransferSyntaxUID = pydicom.uid.ExplicitVRLittleEndian
    ds.file_meta.MediaStorageSOPClassUID = "1.2.840.10008.5.1.4.1.1.4"  # MR Image Storage
    ds.file_meta.MediaStorageSOPInstanceUID = "1.2.3.4"
    out = io.BytesIO()
    ds.save_as(out, enforce_file_format=True)
    return out.getvalue()


def test_dicom_reads_the_listed_header_fields_only(tmp_path):
    data = dicom_bytes()
    r = dicom.read(data, filename="okonkwo_mrn778812.dcm")
    e = r.entries[0]
    assert (e.kind, e.date, e.details["modality"]) == ("imaging", "2026-02-14", "MR")
    assert r.blobs == {} and e.details["attachment"] is None
    assert "Okonkwo" not in json.dumps(dataclasses.asdict(e))
    s = Store(tmp_path)
    g, _ = ingest(s.new("From DICOM", "colorectal"), r, "DICOM header", store=s)
    s.save(g)
    saved = (tmp_path / f"{g.id}.json").read_text()
    for secret in ("Okonkwo", "Adaeze", "MRN", "okonkwo", "mrn", "1961"):
        assert secret not in saved
    assert not (tmp_path / "attachments").exists()  # the DICOM file is never stored
    assert set(e.details["header"]) <= set(dicom.TAGS)
    assert e.details["header"]["PixelSpacing"] == [0.5, 0.5]
    assert dicom.ADAPTER.accepts("scan.bin", data[:4096])


def test_a_relative_file_needs_a_day_or_a_month():
    rel = new_file("T-1", "r", "colorectal", dates="relative")
    assert dicom.read(dicom_bytes(), file=rel).entries == []
    e = dicom.read(dicom_bytes(), file=rel, day=10).entries[0]
    assert e.date == "2000-01-11" and "StudyDate" not in e.details["header"]


def test_dicom_without_pydicom_says_what_to_install(monkeypatch):
    data = dicom_bytes()
    monkeypatch.setitem(sys.modules, "pydicom", None)
    r = dicom.read(data, filename="scan.dcm")
    assert r.entries == [] and "pydicom" in r.rejected[0].reason
