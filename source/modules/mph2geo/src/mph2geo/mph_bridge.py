"""Read a private COMSOL model and stage a self-contained, verified OCC GEO."""

import argparse
from collections import defaultdict, deque
from contextlib import contextmanager
from itertools import product
import json
import math
import os
from pathlib import Path
import re
import sys
import tempfile
import time

UNITS = {
    "nm": 1e-9, "um": 1e-6, "µm": 1e-6, "μm": 1e-6, "mm": 1e-3,
    "cm": 1e-2, "dm": 1e-1, "m": 1.0, "km": 1e3, "uin": 2.54e-8,
    "mil": 2.54e-5, "in": 0.0254, "ft": 0.3048, "mi": 1609.344,
}


def dependencies(embedded_runtime):
    # Appending keeps the interpreter's own extension modules ahead of optional roots.
    module_path = "" if embedded_runtime else os.environ.get("GDS2GEO_MPH_MODULE_PATH", "")
    for entry in module_path.split(os.pathsep):
        if entry:
            root = Path(entry)
            if not root.is_absolute() or not root.is_dir():
                raise ValueError(f"GDS2GEO_MPH_MODULE_PATH entry must be an absolute directory: {entry}")
            sys.path.append(str(root))
    try:
        import gmsh
        import mph
        import numpy
    except ImportError as error:
        if embedded_runtime:
            raise ValueError(f"Bundled Python dependency is unavailable: {error}") from error
        raise ValueError(f"Install MPh/JPype, NumPy and Gmsh 4.11.1 in the configured Python: {error}") from error
    if gmsh.__version__ != "4.11.1":
        raise ValueError(f"Gmsh Python API 4.11.1 is required; found {gmsh.__version__}")
    return gmsh, mph, numpy


def material_data(component, geometry, domain_count, *, material_properties=None):
    mapped_properties = None if material_properties is None else frozenset(material_properties)
    entries = {}
    assigned = {}
    for tag in map(str, component.material().tags()):
        material = component.material(tag)
        if not material.isActive():
            continue
        selection = material.selection()
        ids = list(map(int, selection.entities()))
        if not ids:
            continue
        name = str(material.label())
        if int(selection.dim()) != 3 or str(selection.geom()) != str(geometry.tag()):
            raise ValueError(f"Material '{name}' ({tag}) is assigned outside the selected 3D domains")
        if any(index < 1 or index > domain_count for index in ids):
            raise ValueError(f"Material '{name}' ({tag}) selects an unsupported domain index")
        # COMSOL's later active material overrides earlier materials on overlapping selections.
        assigned.update(dict.fromkeys(ids, tag))
        entries[tag] = (material, name)
    materials = []
    for tag in dict.fromkeys(assigned.values()):
        material, name = entries[tag]
        if str(material.getType()) != "Common":
            raise ValueError(f"Material '{name}' ({tag}) uses unsupported material type {material.getType()}")
        properties = []
        for group_tag in map(str, material.propertyGroup().tags()):
            group = material.propertyGroup(group_tag)
            for key in map(str, group.param()):
                if mapped_properties is not None and key not in mapped_properties:
                    continue
                try:
                    values = list(map(str, group.getStringArray(key)))
                    shape = list(map(int, group.size(key)))
                except Exception as error:
                    raise ValueError(f"Material '{name}' ({tag}) property '{group_tag}.{key}' cannot be read: {error}") from error
                properties.append({"group": group_tag, "name": key, "values": values, "shape": shape})
        for prop in properties:
            for value in prop["values"]:
                expression = value.split("[", 1)[0]
                if re.search(r"[A-Za-z][A-Za-z0-9_.]*\s*\(", expression):
                    raise ValueError(f"Material '{name}' ({tag}) property '{prop['group']}.{prop['name']}' "
                                     f"contains an unsupported function expression: {value}")
        materials.append({"tag": tag, "name": name, "properties": properties})
    return materials, assigned


def geometry_from(model):
    candidates = []
    for tag in map(str, model.component().tags()):
        component = model.component(tag)
        for geo_tag in map(str, component.geom().tags()):
            geometry = component.geom(geo_tag)
            if int(geometry.getSDim()) == 3 and int(geometry.getNDomains()) > 0:
                candidates.append((component, geometry))
    if len(candidates) != 1:
        raise ValueError(f"Expected one finalized 3D geometry with domains; found {len(candidates)}")
    component, geometry = candidates[0]
    if geometry.isAssembly() or geometry.isMesh() or geometry.isVirtual():
        raise ValueError("Assembly, mesh-defined and virtual COMSOL geometries are unsupported")
    return component, geometry


def export_step(geometry, step):
    export = geometry.export()
    export.setType("step")
    export.setLengthUnitSTEP("mm")
    try:
        geometry.exportFinal(str(step))
    except Exception as error:
        raise ValueError(f"COMSOL could not export exact finalized CAD; a licensed CAD export interface is required: {error}") from error


def comsol_data(mph, source, step, scratch, progress=None, *, material_properties=None):
    with comsol_step(progress, "start_session"):
        session = os.environ.get("GDS2GEO_MPH_SESSION", "client-server")
        if session not in {"stand-alone", "client-server"}:
            raise ValueError("GDS2GEO_MPH_SESSION must be stand-alone or client-server")
        if "JAVA_TOOL_OPTIONS" not in os.environ:
            # The JVM may keep preference logs open until process exit on Windows.
            # The CLI owns this private directory and cleans it after the worker exits.
            state = Path(tempfile.mkdtemp(prefix="comsol-state-", dir=scratch))
            preferences = state / "preferences"
            recovery = state / "recovery"
            preferences.mkdir()
            recovery.mkdir()
            os.environ["JAVA_TOOL_OPTIONS"] = f'"-Dcs.prefsdir={preferences}" "-Dcs.recoverydir={recovery}"'
        mph.option("session", session)
        client = mph.start(cores=1)
    loaded = False
    try:
        with comsol_step(progress, "load_model"):
            root = client.java.loadCopy("mph2geo", str(source))
            loaded = True
        with comsol_step(progress, "read_geometry_materials"):
            component, geometry = geometry_from(root)
            count = int(geometry.getNDomains())
            units = str(geometry.lengthUnit())
            if units not in UNITS:
                raise ValueError(f"Unsupported COMSOL length unit '{units}'")
            material_units = str(component.baseSystem().tag())
            materials, assigned = material_data(component, geometry, count, material_properties=material_properties)
        with comsol_step(progress, "read_domain_boundaries"):
            measure = geometry.measureFinal()
            measure.selection().geom(3)
            coordinates = geometry.getVertexCoord()
            domains = {}
            owners = defaultdict(list)
            for tag in range(1, count + 1):
                measure.selection().set(tag)
                bounds = list(map(float, measure.getBoundingBox()))
                faces = list(map(int, geometry.getAdj(3, 2, tag)))
                points = [tuple(float(axis[vertex - 1]) for axis in coordinates)
                          for vertex in set(map(int, geometry.getAdj(3, 0, tag)))]
                domains[tag] = (bounds[::2] + bounds[1::2], float(measure.getVolume()), len(faces), points)
                for face in faces:
                    owners[face].append(tag)
            if len(owners) != int(geometry.getNBoundaries()) or any(len(tags) > 2 for tags in owners.values()):
                raise ValueError("COMSOL geometry has unsupported standalone or non-manifold faces")
        with comsol_step(progress, "export_step"):
            export_step(geometry, step)
        counts = tuple(map(int, geometry.getNEntities()))
        return UNITS[units], material_units, materials, assigned, domains, owners, counts
    finally:
        if loaded:
            client.java.remove("mph2geo")


@contextmanager
def gmsh_session(gmsh):
    gmsh.initialize(["mph2geo", "-nopopup"], readConfigFiles=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        yield
    finally:
        gmsh.finalize()


def dimensions(cad, dimension):
    return [tag for _, tag in cad.getEntities(dimension)]


def boundary(cad, dimension, tag, oriented=False):
    return [index for _, index in cad.getBoundary([(dimension, tag)], combined=False, oriented=oriented)]


def signature(cad, dimension, tag, scale=1):
    mass = cad.occ.getMass(dimension, tag) * scale ** dimension
    center = [value * scale for value in cad.occ.getCenterOfMass(dimension, tag)]
    bounds = [value * scale for value in cad.getBoundingBox(dimension, tag)]
    return mass, center, bounds


def unique_match(items, predicate, what):
    matches = [key for key, value in items.items() if predicate(value)]
    if len(matches) != 1:
        raise ValueError(f"{what}: expected a unique geometric match; found {len(matches)}")
    return matches[0]


def components(tags, incidences):
    incidence_by_tag = {tag: set(incidences(tag)) for tag in tags}
    tags_by_incidence = defaultdict(set)
    for tag, connected in incidence_by_tag.items():
        for item in connected:
            tags_by_incidence[item].add(tag)
    remaining = set(tags)
    for first in sorted(tags, key=abs):
        if first not in remaining:
            continue
        remaining.remove(first)
        queue = deque([first])
        chain = []
        while queue:
            current = queue.popleft()
            chain.append(current)
            for item in sorted(incidence_by_tag[current]):
                adjoining = remaining.intersection(tags_by_incidence.pop(item, ()))
                remaining.difference_update(adjoining)
                queue.extend(sorted(adjoining, key=abs))
        yield chain


class GeoWriter:
    def __init__(self, np, cad, dim, tolerance):
        self.np = np
        self.cad = cad
        self.scale = 1e-3 / dim
        self.tolerance = tolerance / self.scale
        self.lines = ['// COMSOL finalized CAD', 'SetFactory("OpenCASCADE");', f'dim = {dim!r};']
        self.points = {}
        self.curves = {}
        self.surfaces = {}
        self.temporary_surfaces = []
        self.shell = 0
        self.loop = 0

    def xyz(self, values):
        return ", ".join(format(float(value), ".17g") for value in values)

    def point(self, tag):
        if tag not in self.points:
            ident = f"p{tag}"
            position = self.cad.getValue(0, tag, []) * self.scale
            self.lines.extend((f"{ident} = newp;", f"Point({ident}) = {{{self.xyz(position)}}};"))
            self.points[tag] = ident
        return self.points[tag]

    def edge_points(self, tag):
        return boundary(self.cad, 1, abs(tag))

    def sample_curve(self, tag, number):
        low, high = self.cad.getParametrizationBounds(1, tag)
        parameters = self.np.linspace(low[0], high[0], number)
        return self.cad.getValue(1, tag, parameters).reshape((-1, 3))

    def circle_data(self, tag):
        np = self.np
        low, high = self.cad.getParametrizationBounds(1, tag)
        start, middle, end = self.sample_curve(tag, 3)
        tangent = self.cad.getDerivative(1, tag, [low[0]])
        angle = float(high[0] - low[0])
        radius = self.cad.occ.getMass(1, tag) / angle
        tangent = tangent / np.linalg.norm(tangent)
        if math.isclose(angle, math.tau, abs_tol=1e-9):
            quarter = self.cad.getValue(1, tag, [low[0] + math.pi / 2])
            radial = (start - quarter + radius * tangent) / radius
        else:
            radial = (middle - start - radius * math.sin(angle / 2) * tangent) / (
                radius * (math.cos(angle / 2) - 1))
        radial = radial / np.linalg.norm(radial)
        center = start - radius * radial
        normal = np.cross(radial, tangent)
        expected = center + radius * (math.cos(angle) * radial + math.sin(angle) * tangent)
        if np.linalg.norm(expected - end) > self.tolerance:
            raise ValueError(f"Could not reconstruct exact circular edge {tag}")
        return center, radius, radial, tangent, normal, angle

    def curve(self, tag):
        if tag in self.curves:
            return self.curves[tag]
        kind = self.cad.getType(1, tag)
        ident = f"e{tag}"
        self.lines.append(f"{ident} = newl;")
        if kind == "Line":
            endpoints = self.edge_points(tag)
            if len(endpoints) != 2:
                raise ValueError(f"CAD line {tag} is missing two endpoints")
            points = ", ".join(self.point(index) for index in endpoints)
            self.lines.append(f"Line({ident}) = {{{points}}};")
        elif kind == "Circle":
            center, radius, radial, tangent, normal, angle = self.circle_data(tag)
            self.lines.append(f"Circle({ident}) = {{{self.xyz((*center * self.scale, radius * self.scale, 0, angle))}}};")
            # Compose two rotations about the circle center to align its XY frame.
            np = self.np
            yaw = math.atan2(radial[1], radial[0])
            pitch = -math.atan2(radial[2], math.hypot(radial[0], radial[1]))
            y_rotated = np.array([-math.sin(yaw), math.cos(yaw), 0.0])
            twist = math.atan2(float(np.dot(tangent, np.cross(radial, y_rotated))), float(np.dot(tangent, y_rotated)))
            for axis, rotation in (([0, 1, 0], pitch), ([0, 0, 1], yaw), (radial, twist)):
                if abs(rotation) > 1e-15:
                    self.lines.append(f"Rotate {{{{{self.xyz(axis)}}}, {{{self.xyz(center * self.scale)}}}, {rotation:.17g}}} {{ Curve{{{ident}}}; }}")
        else:
            raise ValueError(f"Unsupported CAD edge {tag} of type '{kind}'")
        self.curves[tag] = ident
        return ident

    def perimeter(self, tag):
        return list(dict.fromkeys(boundary(self.cad, 2, tag)))

    def wire_normal(self, area_vector, leading):
        edge, direction = leading
        # Gmsh OCC takes the wire's direction from its first emitted curve.
        if self.cad.getType(1, edge) == "Line":
            start, end = self.sample_curve(edge, 2)
            point = self.cad.getValue(0, self.edge_points(edge)[0], [])
            if self.np.linalg.norm(end - point) < self.np.linalg.norm(start - point):
                direction = -direction
        return direction * area_vector

    def surface(self, tag):
        if tag in self.surfaces:
            return self.surfaces[tag]
        # For disjoint nested loops the outer loop is longer than its inner loops only
        # for convex profiles. Use enclosed area instead, with exact line/circle integrals.
        loops = []
        for edges in components(self.perimeter(tag), self.edge_points):
            trail = []
            origin = self.sample_curve(abs(edges[0]), 2)[0]
            end = origin
            while edges:
                for edge in edges:
                    start, finish = self.sample_curve(abs(edge), 2)
                    if self.np.linalg.norm(start - end) <= self.tolerance:
                        sign, next_point = 1, finish
                        break
                    if self.np.linalg.norm(finish - end) <= self.tolerance:
                        sign, next_point = -1, start
                        break
                else:
                    raise ValueError(f"CAD face {tag} has a disconnected contour")
                edges.remove(edge)
                trail.append((abs(edge), sign))
                end = next_point
            if self.np.linalg.norm(end - origin) > self.tolerance:
                raise ValueError(f"CAD face {tag} has an open contour")
            area_vector = self.np.zeros(3)
            for edge, sign in trail:
                start, finish = self.sample_curve(edge, 2) - origin
                part = self.np.cross(start, finish)
                if self.cad.getType(1, edge) == "Circle":
                    _, radius, _, _, normal, angle = self.circle_data(edge)
                    part += radius * radius * (angle - math.sin(angle)) * normal
                area_vector += sign * part
            self.loop += 1
            name = f"loop{self.loop}"
            curve_names = ", ".join(self.curve(edge) for edge, _ in trail)
            self.lines.extend((f"{name} = newll;", f"Curve Loop({name}) = {{{curve_names}}};"))
            loops.append((float(self.np.linalg.norm(area_vector)), name, area_vector, trail[0]))
        ident = f"s{tag}"
        if not loops:
            raise ValueError(f"CAD face {tag} has no closed contour")
        loops.sort(key=lambda loop: (loop[0], loop[1]), reverse=True)
        loop_names = [name for _, name, _, _ in loops]
        same_winding = True
        if len(loops) > 1:
            _, _, outer_area, outer_edge = loops[0]
            outer_normal = self.wire_normal(outer_area, outer_edge)
            same_winding = all(self.np.dot(outer_normal, self.wire_normal(area, edge)) > 0
                               for _, _, area, edge in loops[1:])
        if same_winding:
            self.lines.extend((f"{ident} = news;", f"Plane Surface({ident}) = {{{', '.join(loop_names)}}};"))
        else:
            # Gmsh 4.11.1 needs matching wire directions for direct holes. Keep
            # both cut operands alive until adjacent faces have used their curves.
            outer = f"outer{tag}"
            cutters = [f"hole{loop}" for loop in loop_names[1:]]
            operands = [outer, *cutters]
            for surface, loop in zip(operands, loop_names):
                self.lines.extend((f"{surface} = news;", f"Plane Surface({surface}) = {{{loop}}};"))
            self.lines.append(f"trim{tag}[] = BooleanDifference {{ Surface{{{outer}}}; }} "
                              f"{{ Surface{{{', '.join(cutters)}}}; }};")
            self.lines.append(f"{ident} = trim{tag}[0];")
            self.temporary_surfaces.extend(operands)
        self.surfaces[tag] = ident
        return ident

    def planar_volume(self, domain, faces):
        shells = []
        for group in components(faces, lambda tag: self.perimeter(abs(tag))):
            self.shell += 1
            name = f"shell{self.shell}"
            surface_names = ", ".join(self.surface(abs(tag)) for tag in group)
            self.lines.extend((f"{name} = newsl;", f"Surface Loop({name}) = {{{surface_names}}};"))
            bboxes = self.np.array([self.cad.getBoundingBox(2, abs(tag)) for tag in group])
            span = bboxes[:, 3:].max(axis=0) - bboxes[:, :3].min(axis=0)
            shells.append((float(self.np.prod(span)), name))
        shell_names = ", ".join(name for _, name in sorted(shells, reverse=True))
        self.lines.extend((f"domain{domain} = newv;", f"Volume(domain{domain}) = {{{shell_names}}};"))

    def curved_volume(self, domain, faces, curved):
        np = self.np
        planes = sorted(set(faces) - set(curved))
        arcs = sorted({edge for face in curved for edge in self.perimeter(face) if self.cad.getType(1, edge) == "Circle"})
        if not arcs:
            raise ValueError(f"COMSOL domain {domain}: cylindrical surface without perpendicular circular trim")
        _, _, _, _, axis, _ = self.circle_data(arcs[0])
        parallel = []
        for face in planes:
            uv_min, uv_max = self.cad.getParametrizationBounds(2, face)
            normal = self.cad.getNormal(face, [(lo + hi) / 2 for lo, hi in zip(uv_min, uv_max)])
            if abs(float(np.dot(axis, normal))) > 1 - 1e-11:
                parallel.append(face)
        if len(parallel) != 2:
            raise ValueError(f"COMSOL domain {domain}: unsupported cylindrical trims; expected two perpendicular planar caps")
        start, end = parallel
        displacement = np.array(self.cad.occ.getCenterOfMass(2, end)) - self.cad.occ.getCenterOfMass(2, start)
        if np.linalg.norm(np.cross(displacement, axis)) > self.tolerance or np.linalg.norm(displacement) <= self.tolerance:
            raise ValueError(f"COMSOL domain {domain}: cylindrical trims are not a straight extrusion")
        cap = self.surface(start)
        self.lines.append(f"extrusion{domain}[] = Extrude {{{self.xyz(displacement * self.scale)}}} {{ Surface{{{cap}}}; }};")
        self.lines.append(f"domain{domain} = extrusion{domain}[1];")

    def volume(self, domain, tag):
        faces = list(dict.fromkeys(map(abs, boundary(self.cad, 3, tag))))
        curved = [face for face in faces if self.cad.getType(2, face) == "Cylinder"]
        if curved:
            self.curved_volume(domain, faces, curved)
        else:
            self.planar_volume(domain, faces)

    def write(self, domains, output):
        for domain, tag in sorted(domains.items()):
            self.volume(domain, tag)
        if self.temporary_surfaces:
            self.lines.append(f"Delete {{ Surface{{{', '.join(self.temporary_surfaces)}}}; }}")
        if len(domains) > 1:
            volumes = ", ".join(f"domain{domain}" for domain in sorted(domains))
            self.lines.append(f"BooleanFragments {{ Volume{{{volumes}}}; Delete; }} {{}}")
        output.write_text("\n".join(self.lines) + "\n", encoding="ascii")


def volume_points(cad, tag, scale):
    points = cad.getBoundary([(3, tag)], combined=False, oriented=False, recursive=True)
    return [tuple(float(value) * scale for value in cad.getValue(0, point, []))
            for dimension, point in set(points) if dimension == 0]


def matching_points(left, right, tolerance):
    if not left or len(left) != len(right):
        return False

    def key(point):
        return tuple(math.floor(coordinate / tolerance) for coordinate in point)

    cells = defaultdict(list)
    for point in right:
        cells[key(point)].append(point)
    for point in left:
        x, y, z = key(point)
        neighbors = [(x + dx, y + dy, z + dz) for dx, dy, dz in product((-1, 0, 1), repeat=3)]
        nearby = [(cell, other) for cell in neighbors for other in cells.get(cell, ())
                  if all(abs(a - b) <= tolerance for a, b in zip(point, other))]
        if len(nearby) != 1:
            return False
        cell, other = nearby[0]
        cells[cell].remove(other)
    return True


def match_source(cad, np, source, scale, tolerance):
    step = {tag: (signature(cad, 3, tag, scale), len(set(boundary(cad, 3, tag))))
            for tag in dimensions(cad, 3)}
    if len(step) != len(source):
        raise ValueError("Native STEP export changed the number of COMSOL domains")
    result = {}
    for domain, (bounds, volume, face_count, points) in source.items():
        # COMSOL's geometric measure uses a rendering approximation for volume.
        candidates = {tag: sig for tag, (sig, faces) in step.items()
                      if faces == face_count and math.isclose(sig[0], volume, rel_tol=0.01)}
        same_bounds = [tag for tag, sig in candidates.items()
                       if np.allclose(sig[2], bounds, rtol=0, atol=tolerance)]
        if len(same_bounds) == 1:
            candidate = same_bounds[0]
        else:
            # Different CAD kernels bound arbitrarily oriented circles differently.
            # Use all exact topological vertex coordinates to resolve such domains.
            candidate = unique_match(
                {tag: volume_points(cad, tag, scale) for tag in candidates},
                lambda other: matching_points(points, other, tolerance),
                f"COMSOL domain {domain} in native STEP export",
            )
        if candidate in result.values():
            raise ValueError(f"Native STEP export did not preserve COMSOL domain {domain} topology")
        result[domain] = candidate
    return result


def signatures(cad, domains, scale):
    solids = {}
    faces = defaultdict(dict)
    for domain, tag in domains.items():
        solids[domain] = signature(cad, 3, tag, scale)
        for face in set(boundary(cad, 3, tag)):
            faces[domain][face] = (cad.getType(2, face), signature(cad, 2, face, scale))
    return solids, faces


def open_geo(gmsh, output, dim):
    cad = gmsh.model
    gmsh.clear()
    gmsh.open(str(output))
    if list(gmsh.parser.getNumber("dim")) != [dim]:
        raise ValueError("Gmsh evaluated an unexpected GEO length unit")
    return cad


def remove_unattached_geometry(gmsh, output, dim):
    cad = open_geo(gmsh, output, dim)
    deletions = []
    for dimension, keyword in ((1, "Curve"), (0, "Point")):
        unused = [tag for tag in dimensions(cad, dimension) if not len(cad.getAdjacencies(dimension, tag)[0])]
        if unused:
            tags = ", ".join(map(str, unused))
            deletions.append(f"Recursive Delete {{ {keyword}{{{tags}}}; }}\n")
    if deletions:
        with output.open("a", encoding="ascii") as file:
            file.writelines(deletions)
        cad = open_geo(gmsh, output, dim)
    return cad


def audit_geo(gmsh, np, output, dim, initial, owners, tolerance, counts=None):
    cad = open_geo(gmsh, output, dim)
    return audit_loaded_geo(cad, np, initial, owners, tolerance, counts)


def audit_loaded_geo(cad, np, initial, owners, tolerance, counts=None):
    actual_counts = tuple(len(dimensions(cad, dimension)) for dimension in range(4))
    if counts is not None and counts != actual_counts:
        raise ValueError(f"GEO reconstruction changed COMSOL topology counts {counts} to {actual_counts}")
    source_solids, source_faces = initial
    actual_solids = {tag: signature(cad, 3, tag) for tag in dimensions(cad, 3)}
    if len(actual_solids) != len(source_solids):
        raise ValueError("GEO reconstruction changed the number of domains")
    matches = {}
    matched_faces = defaultdict(list)

    def equivalent(left, right):
        return math.isclose(left[0], right[0], rel_tol=1e-8) and all(
            np.allclose(left[index], right[index], rtol=0, atol=tolerance) for index in (1, 2)
        )

    for domain, source in source_solids.items():
        tag = unique_match(actual_solids, lambda sig: equivalent(source, sig), f"COMSOL domain {domain} in GEO")
        if tag in matches.values():
            raise ValueError(f"GEO domain {tag} matches multiple COMSOL domains")
        matches[domain] = tag
        faces = set(boundary(cad, 3, tag))
        if len(faces) != len(source_faces[domain]):
            raise ValueError(f"GEO reconstruction changed the topology of COMSOL domain {domain}")
        actual_faces = {face: (cad.getType(2, face), signature(cad, 2, face)) for face in faces}
        for kind, sig in source_faces[domain].values():
            face = unique_match(actual_faces, lambda face: face[0] == kind and equivalent(face[1], sig),
                                f"COMSOL domain {domain} boundary in GEO")
            matched_faces[face].append(domain)
            del actual_faces[face]
    expected = sorted(tuple(sorted(tags)) for tags in owners.values())
    actual = sorted(tuple(sorted(tags)) for tags in matched_faces.values())
    if expected != actual or set(matched_faces) != set(dimensions(cad, 2)):
        raise ValueError("GEO reconstruction changed COMSOL shared interfaces or left standalone faces")
    return matches


def report_progress(path, stage, status, *, step=None):
    if path is not None:
        step_field = f" step={step}" if step is not None else ""
        with path.open("a", encoding="ascii", newline="\n") as log:
            print(f"mph2geo: stage={stage}{step_field} status={status}", file=log, flush=True)


@contextmanager
def comsol_step(path, step):
    started = time.perf_counter()
    report_progress(path, "read_comsol", "started", step=step)
    yield
    seconds = time.perf_counter() - started
    report_progress(path, "read_comsol", f"completed seconds={seconds:.6f}", step=step)


def bridge(args):
    read_started = time.perf_counter()
    report_progress(args.progress, "read_comsol", "started")
    gmsh, mph, np = dependencies(args.embedded_runtime)
    with tempfile.TemporaryDirectory(prefix="comsol-cad-", dir=args.geo.parent, ignore_cleanup_errors=True) as folder:
        step = Path(folder) / "source.step"
        dim, material_units, materials, assigned, domains, owners, counts = comsol_data(
            mph, args.mph, step, args.geo.parent, args.progress, material_properties=args.material_properties
        )
        report_progress(args.progress, "read_comsol", f"completed seconds={time.perf_counter() - read_started:.6f}")
        geo_started = time.perf_counter()
        report_progress(args.progress, "generate_geo", "started")
        with gmsh_session(gmsh):
            cad = gmsh.model
            cad.add("comsol_exact_cad")
            gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
            cad.occ.importShapes(str(step))
            cad.occ.synchronize()
            for face in dimensions(cad, 2):
                kind = cad.getType(2, face)
                if kind not in {"Plane", "Cylinder"}:
                    raise ValueError(f"COMSOL geometry contains unsupported CAD surface {face} of type '{kind}'")
            scale = 1e-3 / dim
            extent = max(bounds[axis + 3] - bounds[axis] for bounds, _, _, _ in domains.values() for axis in range(3))
            tolerance = max(2e-7, scale * 2e-7, extent * 1e-8)
            # The native OCC STEP bounding boxes include OCC modeling tolerance.
            source_tags = match_source(cad, np, domains, scale, tolerance)
            writer = GeoWriter(np, cad, dim, tolerance)
            writer.write(source_tags, args.geo)
            initial = signatures(cad, source_tags, scale)
            cad = remove_unattached_geometry(gmsh, args.geo, dim)
            matches = audit_loaded_geo(cad, np, initial, owners, tolerance, counts)
    entities = [
        {"dimension": 3, "sourceTag": domain, "geoTag": tag, "materialTag": assigned.get(domain)}
        for domain, tag in sorted(matches.items())
    ]
    args.manifest.write_text(json.dumps({"dim": dim, "materialUnitSystem": material_units,
                                         "materials": materials, "entities": entities},
                                        ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    report_progress(args.progress, "generate_geo", f"completed seconds={time.perf_counter() - geo_started:.6f}")


def main():
    sys.stderr.reconfigure(encoding="utf-8")
    parser = argparse.ArgumentParser()
    parser.add_argument("--embedded-runtime", action="store_true")
    parser.add_argument("--progress", type=Path)
    parser.add_argument("--material-property", dest="material_properties", action="append")
    for option in ("--mph", "--geo", "--manifest"):
        parser.add_argument(option, type=lambda value: Path(value).resolve(), required=True)
    try:
        bridge(parser.parse_args())
    except Exception as error:
        print(f"mph2geo: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    result = main()
    sys.exit(result)
