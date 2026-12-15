"""Native BEAMnrc MODE0/MODE2 particle records, with explicit units and history basis.

The native charged-particle energy is total MeV; IAEA stores kinetic MeV and
must not be decoded using this format. MODE2 adds last-interaction z, not the
scoring-plane coordinate. Both native modes require an explicit scoring z.
"""
from pathlib import Path
import json
import struct
import numpy as np

from minibeam.io.runs import fingerprint

ELECTRON_MASS_MEV = 0.5109989461


def read_header(path, byte_order="auto"):
    path = Path(path)
    if path.suffix.lower() in (".iaeaphsp", ".iaeaheader"):
        raise ValueError("IAEA phase space is a different format; convert it with EGSnrc readphsp first")
    with path.open("rb") as stream:
        raw = stream.read(32)
    mode = raw[:5].decode("ascii", errors="replace")
    if mode not in ("MODE0", "MODE2") or len(raw) < 28:
        raise ValueError("Expected an uncompressed native BEAMnrc MODE0 or MODE2 header")
    record_bytes = 28 if mode == "MODE0" else 32
    size = path.stat().st_size
    candidates = []
    for order in ("<", ">") if byte_order == "auto" else (byte_order,):
        if order not in ("<", ">"):
            raise ValueError("Byte order must be auto, < or >")
        count, photons, emax, emin, histories = struct.unpack(order + "iifff", raw[5:25])
        if (count > 0 and 0 <= photons <= count and size == (count+1)*record_bytes
                and np.isfinite([emax, emin, histories]).all()
                and emax >= 0 and emin >= 0 and histories > 0):
            candidates.append(dict(mode=mode, byte_order=order, record_bytes=record_bytes,
                                   records=count, photons=photons, max_kinetic_MeV=float(emax),
                                   min_electron_kinetic_MeV=float(emin), original_histories=float(histories)))
    if len(candidates) != 1:
        raise ValueError("Native phase-space header/count/byte order disagrees with file length or history basis")
    return candidates[0]


def iter_particles(path, z_mm, batch_size=100000, byte_order="auto"):
    """Yield ROOT-style arrays while retaining native history boundaries and LATCH."""
    if not np.isfinite(z_mm) or type(batch_size) is not int or batch_size < 1:
        raise ValueError("Provide finite scoring-plane z in mm and a positive integer batch size")
    header = read_header(path, byte_order)
    order = header["byte_order"]
    fields = [("latch", order+"u4"), *[(key, order+"f4") for key in ("energy", "x", "y", "u", "v", "weight")]]
    if header["mode"] == "MODE2":
        fields.append(("zlast", order+"f4"))
    dtype = np.dtype(fields)
    history = -1
    offset = 0
    photons = 0
    with Path(path).open("rb") as stream:
        stream.seek(header["record_bytes"])
        while offset < header["records"]:
            batch = np.fromfile(stream, dtype=dtype, count=min(batch_size, header["records"]-offset))
            if not all(np.isfinite(batch[key]).all() for key in dtype.names if key != "latch"):
                raise ValueError("Nonfinite native particle record")
            starts = batch["energy"] < 0
            if offset == 0 and not starts[0]:
                raise ValueError("First particle has no new-history energy marker; history grouping is unavailable")
            history_ids = np.cumsum(starts, dtype=np.int64) + history
            history = int(history_ids[-1])
            electron = (batch["latch"] & (1 << 30)) != 0
            positron = ~electron & ((batch["latch"] & (1 << 29)) != 0)
            pdg = np.where(electron, 11, np.where(positron, -11, 22)).astype(np.int32)
            photons += int((pdg == 22).sum())
            kinetic = np.abs(batch["energy"].astype(float)) - (pdg != 22)*ELECTRON_MASS_MEV
            transverse = batch["u"].astype(float)**2 + batch["v"].astype(float)**2
            if np.any(kinetic < -1e-6) or np.any(transverse > 1 + 2e-6):
                raise ValueError("Unphysical total particle energy or direction cosines in native phase space")
            w = np.copysign(np.sqrt(np.maximum(0., 1-transverse)), batch["weight"])
            result = dict(KineticEnergy=np.maximum(0., kinetic), Weight=np.abs(batch["weight"].astype(float)),
                          PDGCode=pdg, PrePosition_X=batch["x"].astype(float)*10,
                          PrePosition_Y=batch["y"].astype(float)*10,
                          PrePosition_Z=np.full(len(batch), float(z_mm)),
                          PreDirection_X=batch["u"].astype(float), PreDirection_Y=batch["v"].astype(float),
                          PreDirection_Z=w, EventID=history_ids, OriginalHistoryID=history_ids,
                          TrackID=np.arange(offset+1, offset+len(batch)+1, dtype=np.int64),
                          EGS_LATCH=batch["latch"].astype(np.uint32), EGS_NewHistory=starts)
            if "zlast" in dtype.names:
                result["EGS_LastInteractionZ_mm"] = batch["zlast"].astype(float)*10
            offset += len(batch)
            yield result
    if photons != header["photons"] or history+1 > header["original_histories"] + .5:
        raise ValueError("Particle species/history markers disagree with native header")


def export_root(input_path, output_path, z_mm, stage, byte_order="auto", overwrite=False):
    import uproot
    input_path, output_path = Path(input_path), Path(output_path)
    if stage not in ("applicator-exit", "post-collimator"):
        raise ValueError("Choose the recorded phase-space stage explicitly")
    if input_path.resolve() == output_path.resolve() or (output_path.exists() and not overwrite):
        raise FileExistsError("Choose a different, new ROOT output file")
    header = read_header(input_path, byte_order)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    histories_seen = records = forward = 0
    try:
        with uproot.recreate(output_path) as target:
            created = False
            for batch in iter_particles(input_path, z_mm, byte_order=byte_order):
                if not created:
                    target.mktree("PhaseSpace", {key: value.dtype for key, value in batch.items()})
                    created = True
                target["PhaseSpace"].extend(batch)
                histories_seen += int(batch["EGS_NewHistory"].sum())
                records += len(batch["Weight"])
                forward += int((batch["PreDirection_Z"] > 0).sum())
    except Exception:
        output_path.unlink(missing_ok=True)
        raise
    metadata = dict(schema_version=1, input=fingerprint(input_path), native_header=header,
                    phase_space_stage=stage, scoring_plane_z_mm=float(z_mm), records=records,
                    forward_records=forward, original_source_histories=header["original_histories"],
                    recorded_history_groups=histories_seen, selection="all native records; no filtering or recycling",
                    kinetic_energy_conversion="abs(native total energy) minus electron rest energy for charged particles",
                    coordinate_conversion="native cm to mm; scoring-plane z supplied explicitly",
                    history_policy="native energy-sign boundaries; missing zero-crossing histories retained only in header count",
                    track_id_policy="sequential imported-record identifiers; native format has no track identifier",
                    uncertainty="native history groups preserved; standard one-record Gate replay does not preserve within-history covariance",
                    upstream_run=dict(kind="beam_phase_space", status="complete", actual_events=header["original_histories"],
                                      run=dict(events=header["original_histories"], event_units="source particle histories"),
                                      source=dict(model="native EGSnrc phase space", original_source_histories=header["original_histories"])))
    output_path.with_suffix(".json").write_text(json.dumps(metadata, indent=2, allow_nan=False)+"\n")
    return metadata


def write_native(path, particles, original_histories, overwrite=False):
    """Write little-endian MODE0 for a deterministic common-incident benchmark."""
    path = Path(path)
    if path.exists() and not overwrite:
        raise FileExistsError(path)
    n = len(particles["KineticEnergy"])
    if n < 1 or not np.isfinite(original_histories) or original_histories < 1:
        raise ValueError("Native fixture needs particles and a positive original-history count")
    pdg = np.asarray(particles["PDGCode"])
    if not np.isin(pdg, (11, -11, 22)).all():
        raise ValueError("Native BEAM phase space supports electrons, positrons and photons")
    dtype = np.dtype([("latch", "<u4"), *[(key, "<f4") for key in ("energy", "x", "y", "u", "v", "weight")]])
    data = np.zeros(n, dtype=dtype)
    data["latch"] = np.where(pdg == 11, 1 << 30, np.where(pdg == -11, 1 << 29, 0))
    kinetic = np.asarray(particles["KineticEnergy"], dtype=float)
    if not np.isfinite(kinetic).all() or np.any(kinetic <= 0):
        raise ValueError("Benchmark kinetic energies must be finite and positive")
    groups = np.asarray(particles.get("OriginalHistoryID", np.arange(n)))
    starts = np.r_[True, groups[1:] != groups[:-1]]
    if np.any(np.diff(groups) < 0) or np.count_nonzero(starts) > original_histories:
        raise ValueError("History IDs must be contiguous ordered groups within original-history count")
    data["energy"] = kinetic + (pdg != 22)*ELECTRON_MASS_MEV
    data["energy"][starts] *= -1
    for native, key in (("x", "PrePosition_X"), ("y", "PrePosition_Y")):
        data[native] = np.asarray(particles[key])/10
    for native, key in (("u", "PreDirection_X"), ("v", "PreDirection_Y")):
        data[native] = particles[key]
    direction_z = np.asarray(particles["PreDirection_Z"], dtype=float)
    weight = np.asarray(particles["Weight"], dtype=float)
    norm = data["u"].astype(float)**2 + data["v"].astype(float)**2 + direction_z**2
    if (not np.isfinite(weight).all() or np.any(weight < 0) or not np.isfinite(norm).all()
            or not np.allclose(norm, 1, atol=2e-6)):
        raise ValueError("Particle weights/directions are invalid")
    data["weight"] = np.copysign(weight, direction_z)
    photons = kinetic[pdg == 22]
    electrons = kinetic[pdg == 11]
    header = b"MODE0" + struct.pack("<iifff", n, len(photons), float(kinetic.max()),
                                     float(electrons.min()) if len(electrons) else 0., float(original_histories)) + b"\0"*3
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("wb") as stream:
        stream.write(header)
        stream.write(data.tobytes())
    return read_header(path)
