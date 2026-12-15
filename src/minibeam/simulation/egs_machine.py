"""Independent Gate translation of the archived BEAMnrc electronFLASH inputs.

Lengths in the inputs are centimetres. Gate geometry and reports use mm.
The archived PEGS compositions are preserved, including its carbon TecaPeek.
"""
from pathlib import Path
import math
import re
import numpy as np

from minibeam.io.datasets import fingerprint


REFERENCE = Path(__file__).resolve().parents[3] / "EGS"
PEGS = REFERENCE / "521icru_Tecapeek_RW3.pegs4dat"
APPLICATORS_MM = (10, 30, 40, 70, 100)
ENERGIES_MEV = (7, 9, 12, 15, 20, 25, 30)
SOURCE_FWHM_MM = .5
SOURCE_SIGMA_MM = SOURCE_FWHM_MM / (2*math.sqrt(2*math.log(2)))
ELECTRON_REST_MEV = .5109989461
TECA_HCO = dict(density_g_cm3=1.32, elements=['H','C','O'],
    mass_fractions=[.0476,.7619,.1905], gate_name='electronFLASH_TecaPeek_HCO',
    definition='User-selected Gate-example H/C/O mass mixture; archived PEGS composition is preserved separately')


def _numbers(line):
    values = []
    for token in line.split("#", 1)[0].split(","):
        try:
            values.append(float(token.strip()))
        except ValueError:
            break
    return values


def read_spectrum(path):
    """Read EGS upper-bin edges, interpreting MODE 0 counts or MODE 1 density."""
    path = Path(path)
    lines = [line.strip() for line in path.read_text().splitlines() if line.strip()]
    if len(lines) < 3:
        raise ValueError("EGS spectrum needs a title, N/Emin/MODE header and bins")
    header = _numbers(lines[1])
    if len(header) != 3 or header[0] != int(header[0]) or header[2] not in (0, 1):
        raise ValueError("Spectrum header must be N, Emin, MODE (0 counts/bin or 1 counts/MeV)")
    count, lower, mode = int(header[0]), header[1], int(header[2])
    if len(lines) - 2 != count:
        raise ValueError(f"{path.name} declares {count} spectrum bins but contains {len(lines)-2} rows")
    bins = np.asarray([_numbers(line) for line in lines[2:]], dtype=float)
    if bins.shape != (count, 2) or not np.isfinite(bins).all() or not np.isfinite(lower):
        raise ValueError("EGS spectrum bin count or energy/weight values are invalid")
    edges = np.r_[lower, bins[:, 0]]
    widths = np.diff(edges)
    if lower < 0 or np.any(widths <= 0) or np.any(bins[:, 1] < 0):
        raise ValueError("Spectrum needs increasing nonnegative energy edges and nonnegative weights")
    masses = bins[:, 1]*widths if mode == 1 else bins[:, 1]
    if masses.sum() <= 0:
        raise ValueError("Spectrum must have positive total probability")
    probabilities = masses/masses.sum()
    return dict(edges_MeV=edges.tolist(), probabilities=probabilities.tolist(),
                density_per_MeV=(probabilities/widths).tolist(), egs_mode=mode,
                mean_MeV=float(np.dot(probabilities, (edges[:-1]+edges[1:])/2)),
                source=fingerprint(path), sampling="uniform inside each bin; bin mass includes its width")


def spectrum_path(energy_mev=9, variant="oct24"):
    if energy_mev not in ENERGIES_MEV:
        raise ValueError(f"Choose one of the supplied spectra: {ENERGIES_MEV} MeV")
    if variant not in ("oct24", "old", "roma40", "roma100"):
        raise ValueError("Spectrum variant must be oct24, old, roma40 or roma100")
    if variant.startswith("roma"):
        if energy_mev not in (7, 9):
            raise ValueError("Roma spectra exist only for 7 and 9 MeV")
        filename = f"EFRoma{energy_mev}MeV_{variant[4:]}.spectrum"
    elif energy_mev in (7, 9):
        if variant == "old" and energy_mev != 9:
            raise ValueError("The old spectrum exists only for 9 MeV")
        filename = f"EF{energy_mev}MeV_{'old' if variant == 'old' else 'Ott24'}.spectrum"
    else:
        if variant != "oct24":
            raise ValueError("Virtual energies use their supplied tables, not an inferred shift or spectrum variant")
        filename = f"EF{energy_mev}MeV.spectrum"
    return REFERENCE / "SPETTRI" / filename


def materials_from_pegs(path=PEGS):
    """Extract density and normalized elemental mass contributions from PEGS headers."""
    lines = Path(path).read_text().splitlines()
    materials = {}
    for index, line in enumerate(lines):
        match = re.match(r"\s*MEDIUM=([^,]+),", line)
        if match is None:
            continue
        medium = match[1].strip()
        header = lines[index+1]
        density = float(re.search(r"RHO=\s*([\d.Ee+-]+)", header)[1])
        ne = int(re.search(r"NE=\s*(\d+)", header)[1])
        elements, masses = [], []
        for row in lines[index+2:index+2+ne]:
            element = re.search(r"ASYM=\s*([A-Za-z]+)", row)
            mass = re.search(r"RHOZ=\s*([\d.Ee+-]+)", row)
            if element is None or mass is None:
                raise ValueError(f"Incomplete PEGS composition for {medium}")
            elements.append(element[1].capitalize())
            masses.append(float(mass[1]))
        masses = np.asarray(masses)
        if density <= 0 or not np.isfinite(density) or not np.isfinite(masses).all() or np.any(masses < 0) or masses.sum() <= 0:
            raise ValueError(f"Invalid PEGS composition for {medium}")
        materials[medium] = dict(density_g_cm3=density, elements=elements,
            mass_fractions=(masses/masses.sum()).tolist(),
            gate_name="EGS_"+re.sub(r"[^A-Za-z0-9_]", "_", medium))
    return materials


def _transport_parameters(text):
    result = {}
    for label, key in (("ECUT", "electron_total_cut_MeV"), ("PCUT", "photon_cut_MeV"), ("SMAX", "max_step_cm")):
        match = re.search(r"Global\s+"+label+r"\s*=\s*([\d.eE+-]+)", text, re.I)
        if match:
            result[key] = float(match[1])
    if "electron_total_cut_MeV" in result:
        result["electron_kinetic_cut_MeV"] = result["electron_total_cut_MeV"]-ELECTRON_REST_MEV
    result["cut_note"] = "EGS transport energy cutoffs; these are not Gate production range cuts"
    return result


def read_flatfilt(path):
    """Read every conical radial region, including outer air, from a BEAM input."""
    text = Path(path).read_text()
    sections = re.split(r"\*+ start of CM FLATFILT with identifier\s+([^*]+)\*+", text)
    if len(sections) < 3:
        raise ValueError("No FLATFILT components in input")
    layers, components = [], []
    for i in range(1, len(sections), 2):
        name = sections[i].strip()
        block = sections[i+1].split("***********", 1)[0]
        rows = [line.strip() for line in block.splitlines() if line.strip()]
        rmax = _numbers(rows[0])[0]*10
        z = _numbers(rows[2])[0]*10
        nlayer = int(_numbers(rows[3])[0])
        cursor = 4
        current = []
        for k in range(nlayer):
            header = _numbers(rows[cursor]); cursor += 1
            if len(header) < 2 or header[0] != int(header[0]):
                raise ValueError("Invalid FLATFILT layer header")
            ncone, thickness = int(header[0]), header[1]*10
            top = _numbers(rows[cursor]); bottom = _numbers(rows[cursor+1]); cursor += 2
            if len(top) != ncone or len(bottom) != ncone or thickness <= 0:
                raise ValueError("Invalid FLATFILT cone count or thickness")
            top, bottom = np.asarray([0., *top])*10, np.asarray([0., *bottom])*10
            top, bottom = np.r_[top, rmax], np.r_[bottom, rmax]
            if np.any(np.diff(top) <= 0) or np.any(np.diff(bottom) <= 0):
                raise ValueError("FLATFILT radial boundaries must increase inside RMAX")
            current.append(dict(component=name, layer=k+1, z_min_mm=z, z_max_mm=z+thickness,
                                lower_radii_mm=top.tolist(), upper_radii_mm=bottom.tolist()))
            z += thickness
        for layer in current:
            regions = []
            for j in range(len(layer["lower_radii_mm"])-1):
                cuts = _numbers(rows[cursor]); material = rows[cursor+1]; cursor += 2
                if len(cuts) < 2 or not re.fullmatch(r"[A-Za-z0-9_\[\]]+", material):
                    raise ValueError("Invalid FLATFILT material row")
                regions.append(dict(material=material, electron_total_cut_MeV=cuts[0], photon_cut_MeV=cuts[1],
                    rmin1_mm=layer["lower_radii_mm"][j], rmax1_mm=layer["lower_radii_mm"][j+1],
                    rmin2_mm=layer["upper_radii_mm"][j], rmax2_mm=layer["upper_radii_mm"][j+1]))
            layer["regions"] = regions
        components.append(dict(name=name, z_min_mm=current[0]["z_min_mm"], z_max_mm=z, rmax_mm=rmax))
        layers.extend(current)
    if any(b["z_min_mm"] < a["z_max_mm"]-1e-8 for a, b in zip(layers, layers[1:])):
        raise ValueError("FLATFILT layers overlap along z")
    return dict(layers=layers, components=components, exit_z_mm=components[-1]["z_max_mm"],
                head_end_z_mm=components[-1]["z_min_mm"], source=fingerprint(path),
                egs_transport=_transport_parameters(text))


def load_machine(applicator_mm=30, energy_mev=9, spectrum_variant="oct24",
                 geometry_profile='estimated-energy', applicator_length_mm=None,
                 applicator_bore_mm=None, applicator_material='reference'):
    if applicator_mm not in APPLICATORS_MM:
        raise ValueError(f"Supplied applicators are {APPLICATORS_MM} mm")
    if energy_mev not in ENERGIES_MEV:
        raise ValueError(f"Supplied beam energies are {ENERGIES_MEV} MeV")
    beam_file = REFERENCE / "ElectronFlash" / f"EF_{7 if energy_mev == 7 and applicator_mm == 30 else 9}MeV_app{applicator_mm}.egsinp"
    model = read_flatfilt(beam_file)
    from .energy_geometry import estimate
    spectrum = read_spectrum(spectrum_path(energy_mev, spectrum_variant))
    adaptation = estimate(energy_mev, spectrum, read_spectrum(spectrum_path(9)), geometry_profile)
    applicator = model['components'][-1]
    reference_length = applicator['z_max_mm']-applicator['z_min_mm']
    reference_exit = model['exit_z_mm']
    estimated_length = reference_exit*adaptation['source_exit_distance_scale']-applicator['z_min_mm']
    length = estimated_length if applicator_length_mm is None else float(applicator_length_mm)
    if not np.isfinite(length) or length < reference_length-1e-8:
        raise ValueError(f'Applicator axial length must be at least its reference length ({reference_length:g} mm)')
    extension = length-reference_length
    last = model['layers'][-1]
    if extension and (last['lower_radii_mm']!=last['upper_radii_mm'] or
                      not any(r['material']=='PMMA521ICRU' for r in last['regions'])):
        raise ValueError('Only a final straight PMMA applicator section can be extended')
    last['z_max_mm'] += extension
    applicator['z_max_mm'] += extension
    model['exit_z_mm'] += extension
    from .materials import APPLICATOR_MATERIALS
    if applicator_material not in APPLICATOR_MATERIALS:
        raise ValueError('Choose one of the listed applicator materials')
    label, material = APPLICATOR_MATERIALS[applicator_material]
    reference_bore = 2 * last['upper_radii_mm'][1]
    bore = reference_bore if applicator_bore_mm is None else float(applicator_bore_mm)
    if not np.isfinite(bore) or bore <= 0:
        raise ValueError('The applicator exit bore diameter must be finite and positive')
    change = (bore - reference_bore) / 2
    if change or applicator_material != 'reference':
        for layer in model['layers']:
            if layer['component'] != applicator['name']:
                continue
            for side, suffix in (('lower', 1), ('upper', 2)):
                radii = layer[f'{side}_radii_mm']
                if change and np.isclose(radii[1], reference_bore / 2):
                    radii[1] += change
                    radii[2] += change
                    if radii[2] >= radii[3]:
                        raise ValueError('The requested bore and reference wall exceed the applicator envelope')
                    for index, region in enumerate(layer['regions']):
                        region[f'rmin{suffix}_mm'] = radii[index]
                        region[f'rmax{suffix}_mm'] = radii[index + 1]
            for region in layer['regions']:
                if region['material'] == 'PMMA521ICRU':
                    region['material'] = material
    model['applicator_geometry'] = dict(inner_diameter_mm=bore, axial_length_mm=length,
        wall_thickness_mm=last['upper_radii_mm'][2] - last['upper_radii_mm'][1],
        wall_material=material, wall_material_label=label)
    adaptation.update(reference_applicator_length_mm=reference_length, reference_source_exit_mm=reference_exit,
        estimated_applicator_length_mm=estimated_length, resolved_applicator_length_mm=length,
        applicator_extension_mm=extension, applicator_length_override_mm=applicator_length_mm,
        extension_policy='Extend final straight section; bore override preserves wall thickness and the upstream entrance',
        validation_status='unvalidated applicator modification' if change or applicator_material != 'reference' else
            'unvalidated geometry modification' if extension or adaptation['provisional'] else 'reference geometry')
    model.update(applicator_mm=applicator_mm, nominal_energy_MeV=energy_mev,
                 spectrum=spectrum, spectrum_variant=spectrum_variant, energy_geometry=adaptation,
                 source_fwhm_mm=SOURCE_FWHM_MM, source_sigma_mm=SOURCE_SIGMA_MM,
                 missing_reference_spectrum_replaced=energy_mev == 9 and applicator_mm in (30, 40),
                 spectrum_selection_note="Oct24 explicitly selected instead of missing EF9MeVFINALE.spectrum"
                     if energy_mev == 9 and applicator_mm in (30,40) and spectrum_variant == "oct24" else "Explicit supplied spectrum; no inferred energy shift")
    return model


def register_materials(sim, tokens=None, teca_profile='archive'):
    import opengate as gate
    tokens = ("AIR521ICRU", "H2O521ICRU", "W700ICRU") if tokens is None else tuple(tokens)
    definitions = materials_from_pegs()
    if teca_profile not in ('archive','hco'):
        raise ValueError('TecaPeek material profile must be archive or hco')
    # 521/700 label changes the EGS transport threshold, not this elemental mixture.
    for token in tokens:
        lookup = 'TecaPeek' if token == 'TecaPeek_HCO' else token.replace("700ICRU", "521ICRU")
        if lookup not in definitions:
            raise ValueError(f"Missing supplied PEGS material: {token}")
        definition = definitions[lookup]
        name = "EGS_"+re.sub(r"[^A-Za-z0-9_]", "_", token)
        if token == 'TecaPeek_HCO' or (lookup.lower() == 'tecapeek' and teca_profile == 'hco'):
            definition=dict(TECA_HCO,archived_pegs_definition=definition)
            name=TECA_HCO['gate_name']
        database = sim.volume_manager.material_database
        if name not in database.new_materials_weights and name not in database.g4_materials:
            database.add_material_weights(name, definition["elements"], definition["mass_fractions"],
                                          definition["density_g_cm3"]*gate.g4_units.g_cm3)
        definition = dict(definition, gate_name=name)
        definitions[token] = definition
    return {token: definitions[token] for token in tokens}



def _kill_guard(sim, name, z_min_mm, z_max_mm, material, radius_mm=None, half_width_mm=None, rotation=None):
    """Match BEAM component escape boundaries instead of transporting bypassing particles."""
    import opengate as gate
    mm = gate.g4_units.mm
    outer = gate.geometry.volumes.BoxVolume(name=name+"_outer")
    outer.size = [sim.world.size[0]-.01*mm, sim.world.size[1]-.01*mm, (z_max_mm-z_min_mm)*mm]
    if radius_mm is not None:
        inner = gate.geometry.volumes.TubsVolume(name=name+"_inside")
        inner.rmin, inner.rmax = 0., radius_mm*mm
        inner.dz = (z_max_mm-z_min_mm+1)*mm/2
        inner.sphi, inner.dphi = 0., 2*math.pi
    else:
        inner = gate.geometry.volumes.BoxVolume(name=name+"_inside")
        inner.size = [2*half_width_mm*mm, 2*half_width_mm*mm, (z_max_mm-z_min_mm+1)*mm]
    # G4's Boolean-solid rotation places the second solid's coordinate frame;
    # use the inverse of the active rotation used by the physical jaw volumes.
    boolean_rotation = None if rotation is None else np.asarray(rotation).T
    shell = gate.geometry.volumes.subtract_volumes(outer, inner, rotation=boolean_rotation, new_name=name)
    shell.mother = "world"
    shell.material = material
    shell.translation = [0.,0.,(z_min_mm+z_max_mm)/2*mm]
    sim.add_volume(shell)
    actor = sim.add_actor("KillActor",name+"_kill")
    actor.attached_to = name
    return name


def _place_components(sim, layers, components, offset, name, teca_profile):
    """Place a contiguous group of EGS components with a common world Z offset in mm."""
    import opengate as gate
    tokens = {"AIR521ICRU"} | {r["material"] for layer in layers for r in layer["regions"]
                              if not r["material"].startswith('G4_')}
    materials = register_materials(sim, tokens, teca_profile)
    exit_z_mm = offset + components[-1]["z_max_mm"]
    mm = gate.g4_units.mm
    radius = max(c["rmax_mm"] for c in components)
    needed = np.array([radius+10, radius+10, max(abs(offset),abs(exit_z_mm))+10])*2*mm
    sim.world.size = np.maximum(sim.world.size, needed).tolist()
    volume_names = []
    for i, layer in enumerate(layers):
        for j, region in enumerate(layer["regions"]):
            volume = sim.add_volume("Cons", f"{name}_layer_{i+1}_region_{j+1}")
            volume.mother = "world"
            for key in ("rmin1", "rmin2", "rmax1", "rmax2"):
                setattr(volume, key, region[key+"_mm"]*mm)
            volume.dz = (layer["z_max_mm"]-layer["z_min_mm"])/2*mm
            volume.sphi, volume.dphi = 0., 2*math.pi
            volume.translation = [0., 0., (offset+(layer["z_min_mm"]+layer["z_max_mm"])/2)*mm]
            token = region['material']
            volume.material = token if token.startswith('G4_') else materials[token]['gate_name']
            volume_names.append(volume.name)
    guards = []
    for i, component in enumerate(components):
        guards.append(_kill_guard(sim, f"{name}_outside_cm_{i+1}", offset+component["z_min_mm"],
            offset+component["z_max_mm"], materials["AIR521ICRU"]["gate_name"], radius_mm=component["rmax_mm"]))
    return volume_names, guards, materials, radius


def _place_source(sim, spectrum, offset, name, events_per_thread):
    import opengate as gate
    mm = gate.g4_units.mm
    source = sim.add_source("GenericSource", f"{name}_source")
    source.particle = "e-"
    from .source_counts import set_source_counts
    set_source_counts(source, events_per_thread, sim.number_of_threads)
    source.position.type = "disc"
    source.position.radius = 0.
    source.position.sigma_x = SOURCE_SIGMA_MM*mm
    source.position.sigma_y = SOURCE_SIGMA_MM*mm
    source.position.translation = [0., 0., offset*mm]
    source.direction.type = "momentum"
    source.direction.momentum = [0., 0., 1.]
    source.energy.type = "spectrum_histogram"
    source.energy.spectrum_energy_bin_edges = np.asarray(spectrum["edges_MeV"])*gate.g4_units.MeV
    source.energy.spectrum_weights = spectrum["density_per_MeV"]
    source.energy.spectrum_histogram_interpolation = None
    return source


def build_machine(sim, energy_mev=9, applicator_mm=30, exit_z_mm=0., events_per_thread=10000,
                  spectrum_variant="oct24", name="egs", teca_profile='hco',
                  geometry_profile='estimated-energy', applicator_length_mm=None,
                  applicator_bore_mm=None, applicator_material='reference'):
    """Build the full source/head/applicator with its exit anchored in world z."""
    if not np.isfinite(exit_z_mm) or type(events_per_thread) is not int or events_per_thread <= 0:
        raise ValueError("Exit position must be finite and histories per worker a positive integer")
    model = load_machine(applicator_mm, energy_mev, spectrum_variant, geometry_profile, applicator_length_mm,
                         applicator_bore_mm, applicator_material)
    offset = exit_z_mm-model["exit_z_mm"]
    volume_names, guards, materials, radius = _place_components(
        sim, model["layers"], model["components"], offset, name, teca_profile)
    _place_source(sim, model["spectrum"], offset, name, events_per_thread)
    report = dict(model)
    report.update(model="EGS-compatible electronFLASH", source_z_mm=offset, exit_z_mm=float(exit_z_mm),
                  original_exit_z_mm=model["exit_z_mm"], volume_names=volume_names, kill_guard_names=guards,
                  air_material=materials["AIR521ICRU"]["gate_name"], materials=materials,
                  bounds_min_mm=[-radius,-radius,offset], bounds_max_mm=[radius,radius,float(exit_z_mm)],
                  materials_file=fingerprint(PEGS), module=fingerprint(__file__),
                  material_profile=teca_profile,
                  model_revision=('full-beamline-hco-energy-v2' if model['energy_geometry']['validation_status']!='reference geometry'
                      else 'full-beamline-hco-v1') if teca_profile=='hco' else 'archived-egs-materials-v1',
                  material_overrides={'TecaPeek':dict(TECA_HCO)} if teca_profile=='hco' else {},
                  dose_comparison_status="requires matched EGS transport and cut-convergence validation")
    return report


def read_jaws(path, thickness_mm=None, thickness_scale=1.):
    """Read parallel rectangular jaw openings from actual input rows, not filenames."""
    text = Path(path).read_text()
    sections = re.split(r"\*+ start of CM JAWS with identifier\s+([^*]+)\*+", text)
    pairs = []
    for i in range(1, len(sections), 2):
        rows = [line.strip() for line in sections[i+1].split("***********", 1)[0].splitlines() if line.strip()]
        half_width = _numbers(rows[0])[0]*10
        if int(_numbers(rows[2])[0]) != 1 or rows[3] not in ("X","Y"):
            raise ValueError("This model supports one X or Y jaw pair per archived component")
        coords = _numbers(rows[4])
        if len(coords) != 6 or not np.isclose(coords[2],coords[3]) or not np.isclose(coords[4],coords[5]):
            raise ValueError("The Gate translation requires the supplied parallel jaw faces")
        zmin,zmax,positive,_,negative,_ = np.asarray(coords)*10
        if not -half_width < negative < positive < half_width or zmax <= zmin:
            raise ValueError("Jaw faces must be ordered inside the square component boundary")
        pairs.append(dict(axis=rows[3].lower(), half_width_mm=half_width, z_min_mm=float(zmin), z_max_mm=float(zmax),
                          low_mm=float(negative), high_mm=float(positive), material=rows[7]))
    if len(pairs) != 2 or {p["axis"] for p in pairs} != {"x","y"}:
        raise ValueError("Expected exactly one X and one Y jaw pair")
    if (not np.isfinite(thickness_scale) or thickness_scale<=0 or
            thickness_mm is not None and (not np.isfinite(thickness_mm) or thickness_mm<=0)):
        raise ValueError('Rectangular jaw thickness and scale must be finite and positive')
    previous_reference = previous_new = 0.
    for pair in pairs:
        start, end = pair['z_min_mm'], pair['z_max_mm']
        thickness = (end-start)*thickness_scale if thickness_mm is None else float(thickness_mm)
        pair['reference_thickness_mm'] = end-start
        pair['z_min_mm'] = previous_new + start-previous_reference
        pair['z_max_mm'] = pair['z_min_mm'] + thickness
        previous_reference, previous_new = end, pair['z_max_mm']
    return dict(pairs=pairs, source=fingerprint(path), egs_transport=_transport_parameters(text),
                thickness_scale=float(thickness_scale), thickness_override_mm=thickness_mm,
                positions_mm=[next(p for p in pairs if p["axis"]==axis)[key] for axis in ("x","y") for key in ("low_mm","high_mm")])


def build_jaws(sim, jaw_positions_mm=(-5.,5.,-5.,5.), z_mm=0., rotation_deg=0., name="egs_jaws", input_path=None, model=None):
    """Build four independent tungsten jaws; z_mm anchors the EGS local z=0 plane."""
    import opengate as gate
    from copy import deepcopy
    model = read_jaws(input_path or REFERENCE/"jaws/jaw9MeV_1cm.egsinp") if model is None else deepcopy(model)
    positions = np.asarray(jaw_positions_mm, dtype=float)
    if positions.shape != (4,) or not np.isfinite([*positions,z_mm,rotation_deg]).all():
        raise ValueError("Jaw positions need finite Xlow Xhigh Ylow Yhigh values, z and rotation")
    model["positions_mm"] = positions.tolist()
    definitions = register_materials(sim, {"AIR521ICRU", *[p["material"] for p in model["pairs"]]})
    theta = math.radians(rotation_deg)
    rotation = np.array([[math.cos(theta),-math.sin(theta),0.], [math.sin(theta),math.cos(theta),0.], [0.,0.,1.]])
    mm = gate.g4_units.mm
    names = []
    for i,pair in enumerate(model["pairs"]):
        axis = 0 if pair["axis"] == "x" else 1
        low,high = positions[2*axis:2*axis+2]
        edge = pair["half_width_mm"]
        if not -edge < low < high < edge:
            raise ValueError("Each jaw opening must be ordered inside its square component boundary")
        for side,(left,right) in enumerate(((-edge,low),(high,edge))):
            size = [2*edge,2*edge,pair["z_max_mm"]-pair["z_min_mm"]]
            size[axis] = right-left
            center = np.array([0.,0.,z_mm+(pair["z_min_mm"]+pair["z_max_mm"])/2])
            center[axis] = (left+right)/2
            volume = sim.add_volume("Box",f"{name}_{pair['axis']}_{side}")
            volume.mother = "world"
            volume.size = (np.asarray(size)*mm).tolist()
            volume.translation = (rotation@center*mm).tolist()
            volume.rotation = rotation
            volume.material = definitions[pair["material"]]["gate_name"]
            names.append(volume.name)
    guards = []
    previous = 0.
    for i,pair in enumerate(model["pairs"]):
        guards.append(_kill_guard(sim, f"{name}_outside_cm_{i+1}", z_mm+previous,
            z_mm+pair["z_max_mm"], definitions["AIR521ICRU"]["gate_name"],
            half_width_mm=pair["half_width_mm"], rotation=rotation))
        previous = pair["z_max_mm"]
    model.update(z_anchor_mm=float(z_mm), rotation_deg=float(rotation_deg), kill_guard_names=guards,
                downstream_z_mm=float(z_mm+max(p["z_max_mm"] for p in model["pairs"])),
                volume_names=names, materials=definitions)
    return model
