import json

from tumorkit.intake import MAX_BYTES, dicom, fhir, form, image, patient_json, timeline_csv
from tumorkit.intake.labs_reference import lab_entry
from tumorkit.model import add_version, new_file


def test_patient_json_round_trip_and_refusal():
    f = new_file("S-0001", "Synthetic example", "breast", kind="synthetic",
                 now="2026-01-01T00:00:00+00:00")
    f = add_version(f, [lab_entry("CEA", 3.6, "ng/mL", date="2026-01-05", source="typed")],
                    now="2026-01-02T00:00:00+00:00")
    r = patient_json.read(json.dumps(f.to_dict()).encode(), filename="S-0001.json")
    assert r.new_file == f and r.rejected == []
    bad = patient_json.read(b'{"id": 1}', filename="x.json")
    assert bad.new_file is None and "schema" in bad.rejected[0].reason
    d = f.to_dict()
    d["id"] = 1
    assert patient_json.read(json.dumps(d).encode()).rejected[0].reason.startswith("id:")
    assert "JSON" in patient_json.read(b"{not json").rejected[0].reason
    assert patient_json.read(patient_json.ADAPTER.example).new_file.kind == "synthetic"


def test_a_lab_outside_the_details_contract_is_refused():
    f = add_version(new_file("S-0001", "Synthetic example", "breast", kind="synthetic"),
                    [lab_entry("CEA", 3.6, "ng/mL", date="2026-01-05")])
    for change in ({"value": "3.6"}, {"value": None}):
        d = f.to_dict()
        d["entries"][0]["details"].update(change)
        if change["value"] is None:
            del d["entries"][0]["details"]["value"]
        r = patient_json.read(json.dumps(d).encode(), filename="x.json")
        assert r.new_file is None and r.rejected[0].reason.startswith("entries[0].details.value:")


def test_wrong_empty_and_oversized_files_are_refused_not_raised():   # Review Focus 5
    png = b"\x89PNG\r\n\x1a\n" + b"\x00" * 64
    routes = [(fhir.read, {}), (dicom.read, {}), (timeline_csv.read, {}),
              (patient_json.read, {}), (form.read, {"form": "event"}), (image.read, {})]
    deep = b"[" * 100000 + b"]" * 100000   # valid JSON, nested past the recursion limit
    for read, kw in routes:
        wrong = b"Synthetic example, not an image" if read is image.read else png
        for data in (b"", wrong, b"a" * (MAX_BYTES + 1), deep):
            r = read(data, filename="x", **kw)
            assert r.entries == [] and r.rejected and r.new_file is None, read
        assert "too large" in read(b"a" * (MAX_BYTES + 1), **kw).rejected[0].reason
    for read, kw in routes[:1] + routes[3:5]:   # the three JSON routes
        assert "nested too deeply" in read(deep, **kw).rejected[0].reason
