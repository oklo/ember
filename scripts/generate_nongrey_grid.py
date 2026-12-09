#!/usr/bin/env python3
"""Calculate non-grey atmosphere and opacity grids with pinned sources.

Run prepare_nongrey_sources.py first. A JSON specification controls the
physical composition, opacity sampling and atmosphere mesh. Source runs are
restartable only when their complete input fingerprints agree.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import time
from import_nongrey_grid import source_state, source_inputs, import_grid, source_failure, source_float
from prepare_nongrey_sources import digest, data_digest, SOURCES, ROOT
from nongrey_opacity import validate_table, merge_isotherms

MU = 1.66053906660e-24
SOURCE_HMASS = 1.67333e-24
EXPLICIT = {1, 2, 6, 7, 8, 11, 12, 13, 14, 20, 26}
CALCULATION = "TLUSTY208/SYNSPEC54 non-grey LTE convection"


def validate_source_capacity(prepared, spec):
    """Use conservative defaults or the selected executable's saved build limits."""
    limits = dict(MTABT=21, MTABR=19, MDEPTH=400, MFREQ=32000, MFRTAB=64000)
    if "tlusty_build" in prepared:
        build_path = Path(prepared["tlusty_build"])
        if digest(build_path) != prepared.get("tlusty_build_sha256"):
            raise ValueError("TLUSTY build record changed")
        build = json.loads(build_path.read_text())
        if (digest(prepared["tlusty"]) != build["executable_sha256"] or
                build["executable_sha256"] != prepared["executables"]["tlusty"]):
            raise ValueError("TLUSTY build does not describe selected executable")
        headers = [(Path(p), h) for p, h in build["input_sha256"].items()
                   if Path(p).name == "BASICS.FOR"]
        if len(headers) != 1 or digest(headers[0][0]) != headers[0][1]:
            raise ValueError("TLUSTY capacity header missing or changed")
        # Ignore fixed-form comment lines and trailing Fortran comments.
        source = "\n".join(line.split("!")[0] for line in headers[0][0].read_text().splitlines()
                           if line and line[0] not in "Cc*!")
        for key in limits:
            matches = re.findall(r"\b"+key+r"\s*=\s*(\d+)\b", source)
            if len(matches) != 1 or int(matches[0]) < 2:
                raise ValueError("ambiguous TLUSTY capacity: "+key)
            # Isotherm synthesis retains its existing density and spectral caps.
            limits[key] = int(matches[0]) if key == "MTABT" else min(limits[key], int(matches[0]))
    if not 2 <= spec["log_temperature"][0] <= limits["MTABT"] or not 2 <= spec["log_density"][0] <= limits["MTABR"]:
        raise ValueError("opacity axes exceed compiled source capacity")
    if not 20 <= spec["depths"] <= limits["MDEPTH"] or not 2 <= spec["atmosphere_frequencies"] <= limits["MFREQ"]:
        raise ValueError("atmosphere exceeds compiled source capacity")
    if not spec["atmosphere_frequencies"] <= spec["opacity_frequencies"] <= limits["MFRTAB"]:
        raise ValueError("invalid spectral resolution or compiled opacity capacity")
    return limits


def run_opacity_jobs(planes, temperature_values, calculate, jobs):
    """Share one bounded pool across independent composition/temperature jobs."""
    if not 1 <= jobs <= 8:
        raise ValueError("jobs must be 1..8")
    tasks = [(plane, i, temperature_values[i]) for plane in planes
             for i in reversed(range(len(temperature_values)))]
    # Each SYNSPEC process retains molecular line lists. This is a total cap,
    # including when the family contains only one composition.
    with ThreadPoolExecutor(max_workers=min(jobs, 4)) as pool:
        return list(pool.map(calculate, tasks))


def sequence(triad):
    n, lo, hi = triad
    if int(n) != n or n < 2 or n > 100000 or not math.isfinite(lo+hi) or lo >= hi:
        raise ValueError("invalid logarithmic source axis")
    return [10**(lo+(hi-lo)*i/(n-1)) for i in range(n)]


def temperatures(spec):
    reference = sequence(spec["log_temperature"])
    values = spec.get("temperature_K", reference)
    spacing = spec.get("temperature_spacing", "uniform_log")
    if spacing not in ("uniform_log", "explicit"):
        raise ValueError("unknown opacity temperature spacing")
    if len(values) != len(reference) or any(not math.isfinite(v) or v <= 0 for v in values):
        raise ValueError("invalid explicit temperature axis")
    if spacing == "explicit":
        if ("temperature_K" not in spec or any(a >= b for a,b in zip(values, values[1:]))
                or not all(math.isclose(values[i],reference[i],rel_tol=1e-12) for i in (0,-1))):
            raise ValueError("explicit temperature axis endpoints or ordering disagree")
    elif any(not math.isclose(v,r,rel_tol=1e-12) for v,r in zip(values,reference)):
        raise ValueError("explicit temperatures disagree with logarithmic grid")
    return values


def validate_temperature_reader(prepared, spec):
    """An irregular temperature axis requires the interval-search source patch."""
    if spec.get("temperature_spacing", "uniform_log") == "explicit":
        temperatures(spec)
        name = "tlusty208-temperature-axis.patch"
        # Saved columns may use an earlier tested revision of this patch.
        # Their build and executable hashes retain that exact source identity.
        if not re.fullmatch(r"[0-9a-f]{64}", prepared.get("patches", {}).get(name, "")):
            raise ValueError("explicit temperature axis requires the patched TLUSTY reader")


def composition(x, y, metals):
    """GS98 metal proxy with explicit H/He baryonic number counts.

    Non-He elements use the nearest integer mass to the source atomic weight;
    this is a declared representative isotope, not an isotope-resolved line
    library. The mean helium mass gives NHe/rho=(X3/3+X4/4)/mu exactly.
    """
    if len(metals) != 5 or any(v < 0 or not math.isfinite(v) for v in metals):
        raise ValueError("invalid fixed metal abundances")
    z = sum(metals); he4 = 1-x-y-z
    if not x > 0 or not y >= 0 or not he4 >= 0:
        raise ValueError("unphysical atmosphere composition")
    elements = json.loads((SOURCES/"synple-elements.json").read_text())
    masses = [float(round(v)) for v in elements["mass"]]
    masses[0] = 1.
    # An absent helium species still needs a finite source mass. Its tiny
    # numerical abundance below prevents ABN=0 from selecting solar helium.
    masses[1] = (y+he4)/(y/3+he4/4) if y+he4 > 0 else 4.
    fractions = [0.] * 99
    fractions[0] = x; fractions[1] = y+he4
    request = json.loads((ROOT/"data/opacity/sources/tops_gs98_x070_z020.request.json").read_text())
    tokens = request["mixture"].split()[4:]
    raw = {tokens[i+1].lower(): float(tokens[i]) for i in range(0,len(tokens),2)}
    total = sum(raw.values())
    for i, symbol in enumerate(elements["symbol"][2:],2):
        fractions[i] = z * raw.get(symbol.lower(),0.) / total
    # Positive tiny abundances avoid the source convention ABN=0 => solar.
    abundance = [max(v / (m*x),1e-99) for v,m in zip(fractions,masses)]
    weights = [m*MU/SOURCE_HMASS for m in masses]
    if abs(sum(a*w for a,w in zip(abundance,weights))*x*SOURCE_HMASS/MU-1) > 1e-12:
        raise ValueError("baryonic source normalization failed")
    return abundance, weights


def link(path, target):
    path=Path(path); target=Path(target).resolve()
    if path.is_symlink():
        if path.resolve() == target: return
        path.unlink()
    if path.exists(): raise FileExistsError(path)
    path.symlink_to(target, target_is_directory=target.is_dir())


def input_fingerprint(executable_sha256, directory, archived=False):
    """Hash executable identity and exact physical/numerical source inputs."""
    names = ["fort.5","fort.55","fort.2","fort.15","tas","ember-masses.dat","opacity.sha256","physics.json","fort.8",
             "ember-condensates.cfg","condensate-abundances.dat","condensates.sha256"]
    fingerprint=hashlib.sha256()
    fingerprint.update(executable_sha256.encode())
    for name in names:
        p=directory/name
        compressed=False
        if archived and not p.exists() and p.with_name(name+'.gz').exists():
            p=p.with_name(name+'.gz');compressed=True
        # TLUSTY creates an empty unit 2 while starting a full-table run.
        # It is not an input and must not invalidate a completed run's key.
        if p.exists() and (name != "fort.2" or p.stat().st_size):
            content=gzip.decompress(p.read_bytes()) if compressed else p.read_bytes()
            if name!='fort.2' or content:
                fingerprint.update(name.encode()+content)
    return fingerprint.hexdigest()


def execute(executable, directory, required):
    """Never treat a zero exit status alone as Fortran STOP success."""
    key=input_fingerprint(digest(executable),directory); receipt=directory/"completed.json"
    if receipt.exists():
        old=json.loads(receipt.read_text())
        if old["input_sha256"] == key and all((directory/f).exists() and digest(directory/f)==h for f,h in old["outputs"].items()):
            failure=source_failure((directory/'run.log').read_text())
            if failure:raise RuntimeError(f"cached source calculation failed ({failure}); see {directory/'run.log'}")
            return
    # Restart fresh; old generated files cannot masquerade as completion.
    receipt.unlink(missing_ok=True)
    for name in required:
        (directory/name).unlink(missing_ok=True)
    with (directory/"fort.5").open("rb") as source, (directory/"run.log").open("wb") as log:
        start=time.time()
        proc=subprocess.Popen([str(executable)],cwd=directory,stdin=source,stdout=log,stderr=subprocess.STDOUT)
        (directory/"running.json").write_text(json.dumps({"pid":proc.pid,"started_unix":start,"input_sha256":key})+"\n")
        code=proc.wait()
    (directory/"running.json").unlink(missing_ok=True)
    text=(directory/"run.log").read_text()
    failure=source_failure(text)
    if code or failure:
        raise RuntimeError(f"source calculation failed ({failure or code}); see {directory/'run.log'}")
    if not all((directory/f).exists() and (directory/f).stat().st_size > 0 for f in required):
        raise RuntimeError(f"source calculation stopped without outputs; see {directory/'run.log'}")
    receipt.write_text(json.dumps({"input_sha256":key,"seconds":time.time()-start,
        "outputs":{f:digest(directory/f) for f in required+["run.log"]}},indent=2)+"\n")


def opacity_inputs(directory, prepared, spec, x, y, temperature=None):
    directory.mkdir(parents=True,exist_ok=True)
    abundance, masses=composition(x,y,spec["metals"])
    text="9999 9.9\nT F\n 'tas'\n50\n99\n"
    for i,a in enumerate(abundance,1): text+=f'{2 if i in EXPLICIT else 1} {a:.17e} 0\n'
    text+=(SOURCES/"synspec-ap18-ions.dat").read_text()
    (directory/"fort.5").write_text(text)
    (directory/"ember-masses.dat").write_text("\n".join(f"{m:.17e}" for m in masses)+"\n")
    (directory/"tas").write_text("ND=1,IFMOL=1,TMOLIM=10000.\nIOH2H2=1,IOH2HE=1,IOH2H1=1,IOHHE=1\n")
    lo,hi=spec["wavelength_A"]; strength=spec["line_threshold"]
    (directory/"fort.55").write_text(f"-3 0 0\n1 0 0 0\n0 0 0 0 0\n1 0 0 1 0\n2 1 1\n"
        f"{lo:.17g} {-hi:.17g} 200 0 {strength:.17g} {spec['synthesis_spacing_A']:.17g}\n3 20 21 22\n{spec['microturbulence_km_s']:.17g}\n")
    t=temperatures(spec) if temperature is None else [temperature]
    r=sequence(spec["log_density"])
    (directory/"fort.2").write_text(f"{len(t)} {t[0]:.17e} {t[-1]:.17e}\n1\n"
        f"{len(r)} {r[0]:.17e} {r[-1]:.17e}\n{spec['opacity_frequencies']} 1 {lo:.17e} {hi:.17e}\n'opacity.bin' 1\n")
    (directory/"physics.json").write_text(json.dumps({"data":prepared["data_sha256"],
        "lines":prepared["line_list_sha256"]},sort_keys=True)+"\n")
    data=Path(prepared["synple"])/"data"; link(directory/"data",data)
    for unit,path in zip([19,20,21,22],prepared["line_lists"]): link(directory/f"fort.{unit}",path)
    for name in ["CIA_H2H2.dat","CIA_H2H.dat","CIA_H2He.dat","CIA_HHe.dat","irwin_bc.dat","tremblay.dat","tsuji.molec_bc2"]:
        link(directory/name,data/name)
    return abundance,masses


def resample_initial_structure(text, depths, *, allow_coarsen=False):
    """Refine a positive LTE molecular seed, preserving its column endpoints.

    This interpolates an initial guess only. Transfer, hydrostatic and energy
    balance must subsequently converge on the new mesh at full resolution.
    """
    words = text.replace("D", "E").split()
    if len(words) < 2:
        raise ValueError("missing initial atmosphere")
    n, parameters = int(words[0]), int(words[1])
    values = [source_float(v) for v in words[2:]]
    if n < 20 or depths < 20 or parameters != -4 or len(values) != 5*n or (depths < n and not allow_coarsen):
        raise ValueError("invalid initial molecular LTE structure")
    if any(not math.isfinite(v) or v <= 0 for v in values):
        raise ValueError("nonpositive or nonfinite initial structure")
    mass = values[:n]
    if any(a >= b for a,b in zip(mass,mass[1:])):
        raise ValueError("unordered initial column mass")
    columns = [mass] + list(zip(*(values[n+4*i:n+4*i+4] for i in range(n))))
    refined = []
    for column in columns:
        result = []
        for i in range(depths):
            f = i*(n-1)/(depths-1); j = min(int(f),n-2); w = f-j
            result.append(math.exp((1-w)*math.log(column[j])+w*math.log(column[j+1])))
        refined.append(result)
    rows = [f"{depths} -4"] + [f"{v:.17e}" for v in refined[0]]
    rows += [" ".join(f"{c[i]:.17e}" for c in refined[1:]) for i in range(depths)]
    return "\n".join(rows)+"\n"


def energy_balance_tau_division(spec):
    """Depth where TLUSTY adds differential flux balance to local equilibrium."""
    value = spec.get("energy_balance_tau_division", .01)
    if not math.isfinite(value) or not spec["tau_top"] < value < spec.get("tau", spec["tau_bottom"]):
        raise ValueError("invalid energy-balance transition depth")
    return value


def temperature_convergence(spec):
    """Iteration target, bounded below the independent 1e-5 correction check."""
    value = spec.get("temperature_convergence", 1e-6)
    if not math.isfinite(value) or not 0 < value <= 5e-6:
        raise ValueError("invalid source temperature convergence threshold")
    temperature_convergence_text(value)
    return value


def temperature_convergence_text(value):
    """Encode CHMAX exactly within TLUSTY's six-character keyword field."""
    text = repr(float(value))
    if len(text) > 6:
        text = text.replace("e-0", "e-").replace("e+0", "e+")
    if len(text) > 6 or float(text) != value:
        raise ValueError("source temperature convergence threshold must fit "
                         "TLUSTY's six-character field without rounding")
    return text


def bottom_integral_exclusion_depths(spec):
    """Optionally use total-flux balance alone at the deepest point."""
    value = spec.get("bottom_integral_exclusion_depths", 0)
    if value not in (0, 1):
        raise ValueError("bottom_integral_exclusion_depths must be 0 or 1")
    return int(value)


def atmosphere_inputs(directory, prepared, spec, table, abundance, masses, teff, logg, initial=None):
    validate_temperature_reader(prepared, spec)
    bottom = bottom_integral_exclusion_depths(spec)
    if bottom and not re.fullmatch(r"[0-9a-f]{64}", prepared.get("patches", {}).get(
            "tlusty208-bottom-flux.patch", "")):
        raise ValueError("bottom total-flux option requires the patched TLUSTY reader")
    balance_tau = energy_balance_tau_division(spec)
    correction = temperature_convergence(spec)
    chmax = temperature_convergence_text(correction) if "temperature_convergence" in spec else "1.e-6"
    directory.mkdir(parents=True,exist_ok=True)
    text=f"{teff:.17g} {logg:.17g}\nT T\n 'tas'\n0\n92\n"
    # TLUSTY's atomic partition functions support elements through Zn.
    # The GS98 proxy has no nonzero element beyond that range. Preserve
    # the common trace placeholders in molecular chemistry, without
    # activating unsupported atomic partition-function queries.
    if any(v > 1e-90 for v in abundance[30:]):
        raise ValueError("nonzero element beyond source atomic EOS support")
    text+="".join(f"{1 if i < 30 else 0} {v:.17e} 0\n" for i,v in enumerate(abundance[:92]))
    text+="0 0 0 -1 0 0 ' ' ' '\n"
    (directory/"fort.5").write_text(text)
    if initial is not None:
        (directory/"fort.8").write_text(resample_initial_structure(initial, spec["depths"]))
        (directory/"fort.5").write_text(text.replace("T T\n", "T F\n"))
    else:
        (directory/"fort.8").unlink(missing_ok=True)
    (directory/"ember-masses.dat").write_text("\n".join(f"{m:.17e}" for m in masses)+"\n")
    (directory/"tas").write_text(f"IOPTAB=-1,IFRYB=1,IFMOL=1,TMOLIM=10000.,IDLST={bottom},IFRAYL=1\n"
        f"HMIX0={spec['alpha']},ITEK=200,IACC=200,IFRSET={spec['atmosphere_frequencies']}\n"
        # Rybicki convection uses logarithmic gradients. CONOUT and the
        # initial model must use the same discretization (ILGDER=1).
        # Save a full initial-structure checkpoint after each iteration.
        # Only the final independent diagnostics can validate a grid cell.
        f"ND={spec['depths']},NITER=200,CHMAX={chmax},ILGDER=1,IPRIND=2\n"
        f"DPSILT={spec.get('temperature_step_limit', 1.03)},DERT={spec.get('convection_derivative_step',.001)}\n"
        # Solve convection at every interior face, including surface layers.
        # Restrict the optional initial-refinement gap search to one layer.
        "IDCONZ=2,NDCGAP=1\n"
        f"TAUFIR={spec['tau_top']},TAULAS={spec['tau_bottom']},TAUDIV={balance_tau}\n")
    # Explicit numerical control for source comparisons. Omit it by default
    # so existing input bytes and completed-run fingerprints remain unchanged.
    if "newton_relaxation" in spec:
        value = spec["newton_relaxation"]
        if not 0 < value <= 1:
            raise ValueError("invalid Newton relaxation factor")
        with (directory/"tas").open("a") as stream:
            stream.write(f"ORELAX={value:.6g}\n")
    # The table is a dependency, not merely its path.
    (directory/"fort.15").write_text("'opacity.bin' 1\n")
    link(directory/"opacity.bin",table)
    (directory/"opacity.sha256").write_text(digest(table)+"\n")
    (directory/"physics.json").write_text(json.dumps({"data":prepared["data_sha256"]},sort_keys=True)+"\n")
    link(directory/"data",Path(prepared["synple"])/"data")


def truncate_initial_structure(text, log, bottom_tau=None, *, top_tau=None):
    """Cut a verified seed at its measured Rosseland depth, without extrapolation.

    TAULAS controls TLUSTY's grey initialization; it does not reset the mass
    grid of an input structure. A continuation can otherwise inherit a much
    deeper physical column than the nominal input optical depth suggests.
    Optional top truncation retains the first point at or below the requested
    optical depth and every deeper point. It does not resample the retained
    mesh. Both boundaries require independently converged sensitivity checks.
    """
    from bisect import bisect_left, bisect_right
    words = text.replace('D', 'E').split()
    n = int(words[0])
    resample_initial_structure(text, n)
    values = list(map(source_float, words[2:]))
    mass, structure = values[:n], [values[n+4*i:n+4*i+4] for i in range(n)]
    if 'FINAL MODEL ATMOSPHERE' not in log:
        raise ValueError('missing seed optical-depth profile')
    profile = []
    for line in log.rsplit('FINAL MODEL ATMOSPHERE', 1)[1].splitlines():
        row = line.replace('D', 'E').split()
        if len(row) == 11 and row[0].isdigit():
            profile.append(list(map(source_float, row)))
    # TLUSTY writes fort.7 column masses with E15.6 (seven significant
    # digits), while the final diagnostic profile retains full precision.
    # Accept that exact printed representation, without allowing additional
    # disagreement between the checkpoint and its optical-depth profile.
    def same_mass(source, checkpoint):
        return (math.isclose(source, checkpoint, rel_tol=1e-7)
                or float(format(source, '.6e')) == checkpoint)
    if len(profile) != n or any(r[0] != i+1 or not same_mass(r[1], m)
                               for i, (r, m) in enumerate(zip(profile, mass))):
        raise ValueError('seed optical depths do not match its mass grid')
    tau = [r[2] for r in profile]
    if any(not math.isfinite(t) or t <= 0 for t in tau) or any(a >= b for a, b in zip(tau, tau[1:])):
        raise ValueError('invalid seed optical depths')
    cut_mass, cut_structure = mass, structure
    if bottom_tau is not None:
        if not math.isfinite(bottom_tau) or not tau[0] < bottom_tau < tau[-1]:
            raise ValueError('requested seed bottom is not strictly inside its source profile')
        j = bisect_right(tau, bottom_tau)-1
        fraction = math.log(bottom_tau/tau[j])/math.log(tau[j+1]/tau[j])
        def mix(a, b):
            return math.exp((1-fraction)*math.log(a)+fraction*math.log(b))
        cut_mass, cut_structure = mass[:j+1], structure[:j+1]
        if fraction:
            cut_mass.append(mix(mass[j], mass[j+1]))
            cut_structure.append([mix(a, b) for a, b in zip(structure[j], structure[j+1])])
    if top_tau is not None:
        end_tau = tau[-1] if bottom_tau is None else bottom_tau
        if not math.isfinite(top_tau) or not 0 < top_tau < end_tau:
            raise ValueError('requested seed top must be positive and above the bottom')
        i = bisect_left(tau, top_tau)
        cut_mass, cut_structure = cut_mass[i:], cut_structure[i:]
    if len(cut_mass) < 20:
        raise ValueError('truncated seed has fewer than twenty depth points')
    result = f'{len(cut_mass)} -4\n'+'\n'.join(format(v, '.17g') for v in cut_mass)+'\n'
    result += '\n'.join(' '.join(format(v, '.17g') for v in row) for row in cut_structure)+'\n'
    resample_initial_structure(result, len(cut_mass))
    return result


def initial_depth_control(text, directory, bottom_tau=None, top_tau=None):
    """Optionally change a verified donor's computational boundaries."""
    if bottom_tau is None and top_tau is None:
        return text
    from import_nongrey_grid import read_text
    path = Path(directory)/'run.log'
    if not path.exists():
        path = path.with_name('run.log.gz')
    return truncate_initial_structure(text, read_text(path), bottom_tau, top_tau=top_tau)


def convective_tail(initial, depths):
    """Steepen only the tail of a trial structure to seed a convective zone.

    This is a Newton starting guess, not a physical atmosphere prescription.
    The target chemistry, hydrostatic structure and flux must all solve anew.
    """
    words=initial.split();n=int(words[0])
    resample_initial_structure(initial,n)
    if not 2<=depths<n-2:raise ValueError("invalid convective tail depth count")
    mass=list(map(float,words[2:2+n]))
    rows=[list(map(float,words[2+n+4*i:2+n+4*i+4])) for i in range(n)]
    for i in range(n-depths,n):rows[i][0]=max(rows[i][0],rows[i-1][0]*(mass[i]/mass[i-1])**.5)
    return f"{n} -4\n"+'\n'.join(format(v,'.17g') for v in mass)+'\n'+'\n'.join(
        ' '.join(format(v,'.17g') for v in row) for row in rows)+'\n'


def continuation_structure(initial, source_teff, source_logg, teff, logg):
    """Scale a trial LTE profile while preserving its hydrostatic gas pressure.

    T follows the effective-temperature ratio, all number/mass densities
    scale inversely, and column mass scales inversely with gravity. Thus
    both n*k*T and g*m remain fixed. This is an initial guess only: chemistry,
    optical depths and flux must be solved anew at the target coordinates.
    """
    words=initial.replace('D','E').split();n=int(words[0])
    resample_initial_structure(initial,n)
    if min(source_teff,teff)<=0 or not all(math.isfinite(v) for v in
            [source_teff,source_logg,teff,logg]):
        raise ValueError('invalid continuation coordinates')
    ratio=teff/source_teff;gravity=10**(source_logg-logg)
    mass=[source_float(v)*gravity for v in words[2:2+n]]
    rows=[list(map(source_float,words[2+n+4*i:2+n+4*i+4])) for i in range(n)]
    for row in rows:
        row[0]*=ratio
        for j in range(1,4):row[j]/=ratio
    result=f'{n} -4\n'+'\n'.join(format(v,'.17g') for v in mass)+'\n'+'\n'.join(
        ' '.join(format(v,'.17g') for v in row) for row in rows)+'\n'
    resample_initial_structure(result,n)
    return result


def scale_initial_column(initial, factor):
    """Scale a trial column and its hydrostatic pressure at fixed temperature.

    This is a starting guess only. Number and mass densities scale together,
    preserving the initial composition. The source must solve chemistry,
    hydrostatic balance and energy transport again. A deeper trial column is
    useful when gravity continuation would otherwise lose the matching depth.
    """
    if not math.isfinite(factor) or factor <= 0:
        raise ValueError('initial column factor must be finite and positive')
    words=initial.replace('D','E').split();n=int(words[0])
    resample_initial_structure(initial,n)
    if factor==1:return initial
    mass=[source_float(v)*factor for v in words[2:2+n]]
    rows=[list(map(source_float,words[2+n+4*i:2+n+4*i+4])) for i in range(n)]
    for row in rows:
        for j in range(1,4):row[j]*=factor
    result=f'{n} -4\n'+'\n'.join(format(v,'.17g') for v in mass)+'\n'+'\n'.join(
        ' '.join(format(v,'.17g') for v in row) for row in rows)+'\n'
    resample_initial_structure(result,n)
    return result


def archive(path, directory):
    target=directory/(path.name+".gz")
    target.write_bytes(gzip.compress(path.read_bytes(),compresslevel=9,mtime=0))
    return target


def checkpoint_initial_structure(directory, x, y, teff, logg):
    """Read an attested interrupted structure strictly as an initial guess.

    A checkpoint has no final flux/convergence claim and can never supply
    an imported grid cell. Its original input physics and saved bytes are
    checked before a new full atmosphere solve is allowed to use it.
    """
    directory=Path(directory)
    saved=json.loads((directory/"checkpoint.json").read_text())
    if saved.get("kind") != "unconverged_initial_guess":
        raise ValueError("unrecognized atmosphere checkpoint")
    if any(saved.get(k) != v for k,v in zip(["XH","X3","teff_K","log_g"],[x,y,teff,logg])):
        raise ValueError("initial checkpoint grid label mismatch")
    if any(not (directory/f).is_file() or digest(directory/f) != expected
           for f,expected in saved["files"].items()):
        raise ValueError("initial checkpoint checksum mismatch")
    required={"fort.5","fort.7","fort.9","tas","ember-masses.dat","run.log",
              "fort.15","opacity.sha256","physics.json"}
    if not required.issubset(saved["files"]):
        raise ValueError("incomplete initial checkpoint provenance")
    if input_fingerprint(saved["source_executable_sha256"],directory) != saved["input_sha256"]:
        raise ValueError("initial checkpoint input fingerprint mismatch")
    inputs={k:(directory/f).read_text() for k,f in
            [("atmosphere_input","fort.5"),("element_masses","ember-masses.dat"),("parameters","tas")]}
    if (directory/"fort.8").exists():
        if "fort.8" not in saved["files"]:
            raise ValueError("unattested initial checkpoint input structure")
        inputs["initial_structure"]=(directory/"fort.8").read_text()
    source_inputs(inputs,saved["specification"],saved["XH"],saved["X3"],teff,logg,
                  (directory/"run.log").read_text())
    structure=(directory/"fort.7").read_text()
    resample_initial_structure(structure,saved["specification"]["depths"])
    return structure


def completed_initial_structure(directory, spec, teff, logg, depths):
    """Read a completed starting model from working files or the offline archive."""
    directory=Path(directory)

    def contents(name):
        path=directory/name
        return path.read_bytes() if path.exists() else gzip.decompress(
            path.with_name(path.name+".gz").read_bytes())

    saved=json.loads(contents("completed.json"))
    if not {"fort.7","fort.9","run.log"}.issubset(saved["outputs"]):
        raise ValueError("incomplete initial model receipt")
    for filename,expected in saved["outputs"].items():
        if hashlib.sha256(contents(filename)).hexdigest()!=expected:
            raise ValueError("initial model receipt checksum mismatch")
    opacity={"temperature_K":temperatures(spec),"density_g_cm3":sequence(spec["log_density"])}
    state=source_state(contents("run.log").decode(),contents("fort.9").decode(),
                       teff,logg,opacity,spec["tau"],max_flux_error=.05)
    if state["depths"]>depths:
        return None
    structure=contents("fort.7").decode()
    resample_initial_structure(structure,state["depths"])
    return structure


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("prepared",type=Path); p.add_argument("specification",type=Path); p.add_argument("work",type=Path)
    p.add_argument("--jobs",type=int,default=1)
    p.add_argument("--opacity-only",action="store_true")
    p.add_argument("--reuse-opacity",type=Path,help="reuse matching verified isotherm receipts from this work directory")
    p.add_argument("--initial-models",type=Path,help="use completed structures or attested interrupted checkpoints as initial guesses; every final model is solved again")
    p.add_argument("--continuation-models",type=Path,
                   help="prefer nearby accepted atmospheres at the same composition, preserving trial gas pressure while changing Teff/gravity")
    p.add_argument("--composition-donor",type=Path,
                   help="use independently accepted nearby-composition columns as INITIAL GUESSES only; target composition/opacity and final checks unchanged")
    p.add_argument("--initial-top-tau",type=float,
                   help="remove thinner donor layers before refinement to the requested depth count; requires an upper-boundary sensitivity check")
    p.add_argument("--initial-bottom-tau",type=float,
                   help="truncate a verified continuation/donor at its measured Rosseland depth; requires independent lower-boundary checks")
    p.add_argument("--plane",type=int,help="compute only this zero-based composition plane")
    p.add_argument("--convective-initialization",type=int,nargs='+',default=[],
                   help="composition planes to precondition with native CONREF before a separate canonical solve")
    p.add_argument("--convective-iterations",type=int,default=3,
                   help="number of initializer iterations with native CONREF (1..200); canonical replay remains unchanged")
    p.add_argument("--initializer",type=Path,help="receipt for a separately built, bounds-checked convective initializer; final source stays canonical")
    p.add_argument("--convective-tail-depths",type=int,default=0,help="seed a convective gradient in this many bottom trial layers before native refinement")
    a=p.parse_args(); prepared=json.loads(a.prepared.read_text()); spec=json.loads(a.specification.read_text())
    initializer=None
    if a.initializer:
        initializer=json.loads(a.initializer.read_text())
        if digest(initializer['executable'])!=initializer['executable_sha256']:
            raise ValueError("initializer executable changed")
        canonical_source=Path(prepared['tlusty_source'])/'tlusty/tlusty208.f'
        if digest(canonical_source)!=initializer['base_source_sha256']:
            raise ValueError("initializer does not derive from the selected canonical source")
    if a.convective_tail_depths and not 2<=a.convective_tail_depths<spec['depths']-2:
        raise ValueError("invalid convective tail size")
    if not 1<=a.convective_iterations<=200:
        raise ValueError("invalid convective refinement iteration count")
    if a.initial_bottom_tau is not None:
        if (not math.isfinite(a.initial_bottom_tau) or a.initial_bottom_tau <= spec['tau']
                or not (a.continuation_models or a.composition_donor) or a.initial_models):
            raise ValueError('initial bottom depth requires a verified donor and must exceed matching depth')
    if a.initial_top_tau is not None:
        if (not math.isfinite(a.initial_top_tau) or not 0 < a.initial_top_tau < spec['tau']
                or not (a.continuation_models or a.composition_donor) or a.initial_models):
            raise ValueError('initial top depth requires a verified donor and must precede matching depth')
    composition_donor = None
    if a.composition_donor:
        if a.continuation_models or a.initial_models:
            raise ValueError('choose one initialization mechanism')
        from assemble_helium_fraction_atmospheres import load_plane
        donor_spec=json.loads((a.composition_donor/'specification.json').read_text())
        if len(donor_spec['hydrogen'])!=1 or len(donor_spec['helium3'])!=1:
            raise ValueError('one donor composition plane required')
        dx,dy=donor_spec['hydrogen'][0],donor_spec['helium3'][0]
        _,donor_rows,donor_identity,donor_pins,donor_spec=load_plane(
            a.composition_donor,dx,dy/(1-dx-sum(donor_spec['metals'])))
        if not donor_rows:raise ValueError('no independently accepted composition donor')
        composition_donor=(donor_spec,donor_rows,donor_pins)
    initial_spec = None
    continuation_spec = None
    if a.continuation_models:
        continuation_spec=json.loads((a.continuation_models/'specification.json').read_text())
        if any(continuation_spec[k]!=spec[k] for k in ['hydrogen','helium3','metals']):
            raise ValueError('continuation composition axes differ')
    if a.initial_models:
        initial_spec=json.loads((a.initial_models/"specification.json").read_text())
        if any(initial_spec[k] != spec[k] for k in ["hydrogen","helium3","teff_K","log_g","metals"]):
            raise ValueError("initial family axes/composition do not match")
    for name in ["synspec","tlusty"]:
        if digest(prepared[name]) != prepared["executables"][name]: raise ValueError("source executable changed")
    if prepared.get("opacity_method") != spec.get("opacity_method"):
        raise ValueError("opacity method does not match source preparation")
    if len(prepared["line_lists"]) != 4 or len(prepared["line_list_sha256"]) != 4:
        raise ValueError("incomplete source line lists")
    for path, expected in zip(prepared["line_lists"],prepared["line_list_sha256"]):
        if digest(path) != expected: raise ValueError("source line list changed")
    if data_digest(Path(prepared["synple"])/"data") != prepared["data_sha256"]:
        raise ValueError("source continuum/chemistry data changed")
    if not 1 <= a.jobs <= 8: raise ValueError("jobs must be 1..8")
    validate_source_capacity(prepared, spec)
    if not 1 < spec.get("temperature_step_limit", 1.03) <= 1.25:
        raise ValueError("invalid temperature correction limiter")
    if not 0 < spec.get("convection_derivative_step",.001) <= .01:
        raise ValueError("invalid convection derivative step")
    if not 0 < spec.get("newton_relaxation",1.) <= 1:
        raise ValueError("invalid Newton relaxation factor")
    if "initial_depths" in spec and not (20 <= spec["initial_depths"] <= spec["depths"]
            and 2 <= spec["initial_frequencies"] <= spec["atmosphere_frequencies"]):
        raise ValueError("invalid initial atmosphere resolution")
    if not 0 < spec["tau_top"] < spec["tau"] < spec["tau_bottom"]:
        raise ValueError("invalid atmosphere matching depths")
    energy_balance_tau_division(spec)
    if not 0 < spec["alpha"] < 10 or spec["wavelength_A"][0] <= 0 or spec["wavelength_A"][1] <= spec["wavelength_A"][0]:
        raise ValueError("invalid convection or wavelength parameters")
    root=a.work.resolve(); root.mkdir(parents=True,exist_ok=True)
    for filename,value in [("specification.json",spec),("provenance.json",prepared)]:
        existing=root/filename
        if existing.exists() and json.loads(existing.read_text()) != value:
            raise ValueError("source/settings changed: use a new work directory")
        existing.write_text(json.dumps(value,indent=2)+"\n")
    opacity={"temperature_K":temperatures(spec),"density_g_cm3":sequence(spec["log_density"])}
    planes=list(itertools.product(spec["hydrogen"],spec["helium3"]))
    if a.plane is not None and not 0 <= a.plane < len(planes): raise ValueError("invalid composition plane")
    if any(not 0 <= n < len(planes) for n in a.convective_initialization):
        raise ValueError("invalid convective initialization plane")

    def prepare_opacity(item):
        n,(x,y)=item; directory=root/f"plane-{n:03d}"
        tabledir=directory/"opacity"
        abundance,masses=composition(x,y,spec["metals"])
        print(f"computing opacity XH={x:g} X3={y:g}",flush=True)
        return n,x,y,directory,tabledir,abundance,masses

    def calculate_isotherm(job):
        plane,i,t=job
        n,x,y,directory,tabledir,abundance,masses=plane
        # SYNSPEC's binary output is unit 63, regardless of the text-table
        # filename in fort.2. Retain the original sequential record format.
        # Independent isotherms retain completed work if another source
        # state fails. They also avoid hidden cross-temperature source caches.
        d=tabledir/f"temperature-{i:03d}"
        opacity_inputs(d,prepared,spec,x,y,t)
        if a.reuse_opacity and not (d/"completed.json").exists():
            candidates=(a.reuse_opacity/f"plane-{n:03d}"/"opacity").glob("temperature-*")
            old=next((v for v in candidates if (v/"completed.json").exists() and
                      (v/"fort.2").read_bytes()==(d/"fort.2").read_bytes()),None)
            if old is not None:
                for filename in ["fort.63","fort.29","run.log","completed.json"]:
                    shutil.copy2(old/filename,d/filename)
        # execute rechecks both the new input fingerprint and every
        # copied output hash; a mismatched isotherm is recomputed.
        execute(prepared["synspec"],d,["fort.63","fort.29"])
        validate_table(d/"fort.63",abundance,[t],opacity["density_g_cm3"])
        print(f"opacity XH={x:g} X3={y:g}: T={t:g} complete",flush=True)

    def finish_opacity(plane):
        n,x,y,directory,tabledir,abundance,masses=plane
        isotherms=[tabledir/f"temperature-{i:03d}"
                   for i in range(len(opacity["temperature_K"]))]
        merge_isotherms([d/"fort.63" for d in isotherms],tabledir/"fort.63")
        validate_table(tabledir/"fort.63", abundance, opacity["temperature_K"], opacity["density_g_cm3"])

    def calculate_model(job):
        plane,it,teff,ig,logg=job
        n,x,y,directory,tabledir,abundance,masses=plane
        d=directory/f"model-{it:03d}-{ig:03d}"
        if (d/"validated.json").exists() and (d/"completed.json").exists():
            saved=json.loads((d/"completed.json").read_text())
            record=json.loads((d/"validated.json").read_text())
            kinds=["log","convergence","atmosphere_input","element_masses","parameters"]
            if "initial_structure" in record: kinds.append("initial_structure")
            intact=(input_fingerprint(prepared["executables"]["tlusty"],d)==saved["input_sha256"]
                    and all((d/f).exists() and digest(d/f)==h for f,h in saved["outputs"].items())
                    and all((root/record[k]).exists() and digest(root/record[k])==record[k+"_sha256"] for k in kinds)
                    and (d/"opacity.sha256").read_text().strip()==digest(tabledir/"fort.63"))
            if intact:
                # A changed starting-guess choice must not discard a final
                # solution already validated with these source settings.
                from import_nongrey_grid import read_text
                inputs={k:read_text(root/record[k]) for k in kinds if k not in ["log","convergence"]}
                log=read_text(root/record["log"])
                source_inputs(inputs,spec,x,y,teff,logg,log)
                state=source_state(log,read_text(root/record["convergence"]),teff,logg,opacity,spec["tau"])
                if state["depths"] != spec["depths"] or any(record[k] != v for k,v in
                        zip(["XH","X3","teff_K","log_g"],[x,y,teff,logg])):
                    raise ValueError("cached atmosphere label or depth mismatch")
                (d/"failure.json").unlink(missing_ok=True)
                print(f"reused validated XH={x:g} X3={y:g} Teff={teff:g} logg={logg:g}",flush=True)
                return record
        (d/"failure.json").unlink(missing_ok=True)
        (d/"validated.json").unlink(missing_ok=True)
        initial = None
        continuation = None
        if a.continuation_models:
            candidates=[]
            for file in (a.continuation_models/f'plane-{n:03d}').glob('model-*/validated.json'):
                candidate=json.loads(file.read_text())
                if candidate['XH']!=x or candidate['X3']!=y:
                    raise ValueError('continuation composition label mismatch')
                distance=abs(math.log(teff/candidate['teff_K']))+.15*abs(logg-candidate['log_g'])*math.log(10)
                candidates.append((distance,str(file),candidate))
            if candidates:
                _,file,candidate=min(candidates,key=lambda v:(v[0],v[1]))
                old=Path(file).parent
                text=completed_initial_structure(old,continuation_spec,candidate['teff_K'],candidate['log_g'],spec['depths'])
                if text is not None:
                    text=initial_depth_control(text,old,a.initial_bottom_tau,a.initial_top_tau)
                    initial=continuation_structure(text,candidate['teff_K'],candidate['log_g'],teff,logg)
                    continuation={'source':str(old.resolve()),'source_receipt_sha256':digest(old/'completed.json'),
                                  'teff_K':candidate['teff_K'],'log_g':candidate['log_g'],
                                  'method':'pressure-preserving temperature/gravity continuation; starting guess only'}
        if initial is None and composition_donor is not None:
            donor_spec,donor_rows,donor_pins=composition_donor
            # Only Teff/gravity choose between columns: all share one donor composition.
            candidate=min(donor_rows,key=lambda r: abs(math.log(teff/r['coordinates'][2]))
                          +.15*abs(logg-r['coordinates'][3])*math.log(10))
            record=candidate['source_record'];old=Path(candidate['validation']).parent
            text=completed_initial_structure(old,donor_spec,record['teff_K'],record['log_g'],spec['depths'])
            if text is None:raise ValueError('donor depth grid cannot initialize target')
            if any(digest(p)!=h for p,h in donor_pins.items()):
                raise ValueError('composition donor changed after independent validation')
            text=initial_depth_control(text,old,a.initial_bottom_tau,a.initial_top_tau)
            initial=continuation_structure(text,record['teff_K'],record['log_g'],teff,logg)
            continuation={'source':str(old.resolve()),'source_receipt_sha256':digest(old/'completed.json'),
                          'teff_K':record['teff_K'],'log_g':record['log_g'],
                          'donor_XH':record['XH'],'donor_XHe3':record['X3'],
                          'donor_inputs_sha256':donor_pins,
                          'method':'nearby-composition INITIAL GUESS with pressure-preserving Teff/gravity rescaling; target chemistry, opacity, transfer and hydrostatic balance solved anew'}
        if continuation is not None and a.initial_top_tau is not None:
            continuation['initial_top_tau']=a.initial_top_tau
            continuation['upper_boundary_note']='Optically thin donor layers removed before refinement to the requested depth count. Final optical depth and boundary sensitivity must be checked.'
        if continuation is not None and a.initial_bottom_tau is not None:
            continuation['initial_bottom_tau']=a.initial_bottom_tau
            continuation['lower_boundary_note']='Computational lower boundary changed at measured donor optical depth; final depth is solved and lower-boundary sensitivity must be checked.'
        if initial is None and a.initial_models:
            old=a.initial_models/f"plane-{n:03d}"/d.name
            if (old/"completed.json").exists() or (old/"completed.json.gz").exists():
                initial=completed_initial_structure(old,initial_spec,teff,logg,spec["depths"])
            elif (old/"checkpoint.json").exists():
                initial=checkpoint_initial_structure(old,x,y,teff,logg)
        if initial is None and "initial_depths" in spec:
            coarse = {**spec,"depths":spec["initial_depths"],
                      "atmosphere_frequencies":spec["initial_frequencies"]}
            seed = directory/f"seed-{it:03d}-{ig:03d}"
            atmosphere_inputs(seed,prepared,coarse,tabledir/"fort.63",abundance,masses,teff,logg)
            execute(prepared["tlusty"],seed,["fort.7","fort.9"])
            # A coarser solution is a starting guess, never a grid
            # cell. The final model still has the strict 0.2% test.
            source_state((seed/"run.log").read_text(),(seed/"fort.9").read_text(),
                         teff,logg,opacity,spec["tau"],max_flux_error=.05)
            initial = (seed/"fort.7").read_text()
        if n in a.convective_initialization:
            if initial is None:raise ValueError("convective initialization requires a completed starting structure")
            if a.convective_tail_depths:initial=convective_tail(initial,a.convective_tail_depths)
            precondition=directory/f"convective-initial-{it:03d}-{ig:03d}"
            atmosphere_inputs(precondition,prepared,spec,tabledir/"fort.63",abundance,masses,teff,logg,initial)
            tas=precondition/"tas"
            tas.write_text(tas.read_text()+f"ICONRE={a.convective_iterations},ICONRS=1,IMUCON=200,IDEEPC=3,CRFLIM=-1\n")
            executable=initializer['executable'] if initializer else prepared['tlusty']
            execute(executable,precondition,["fort.7","fort.9"])
            source_state((precondition/"run.log").read_text(),(precondition/"fort.9").read_text(),
                         teff,logg,opacity,spec["tau"])
            initial=(precondition/"fort.7").read_text()
        atmosphere_inputs(d,prepared,spec,tabledir/"fort.63",abundance,masses,teff,logg,initial)
        execute(prepared["tlusty"],d,["fort.7","fort.9"])
        state=source_state((d/"run.log").read_text(),(d/"fort.9").read_text(),teff,logg,opacity,spec["tau"])
        if state["depths"] != spec["depths"]:
            raise ValueError("final atmosphere depth count mismatch")
        record={"XH":x,"X3":y,"teff_K":teff,"log_g":logg,"diagnostics":state}
        if continuation is not None:record['continuation']=continuation
        if n in a.convective_initialization:
            files={}
            for filename in ['fort.5','fort.7','fort.8','fort.9','fort.15','tas','ember-masses.dat','opacity.sha256','physics.json','completed.json','run.log']:
                path=archive(precondition/filename,precondition)
                files[str(path.relative_to(root))]=digest(path)
            record['initialization']={'method':f'native CONREF first {a.convective_iterations} iterations, followed by independent canonical solve',
                'convective_tail_depths':a.convective_tail_depths,'source':initializer,
                'executable_sha256':digest(executable),'files_sha256':files}
        files = [("log","run.log"),("convergence","fort.9"),
                              ("atmosphere_input","fort.5"),("element_masses","ember-masses.dat"),
                              ("parameters","tas")]
        if initial is not None: files.append(("initial_structure","fort.8"))
        source_inputs({kind:(d/filename).read_text() for kind,filename in files if kind not in ["log","convergence"]},
                      spec,x,y,teff,logg,(d/"run.log").read_text())
        for name,filename in files:
            path=archive(d/filename,d); record[name]=str(path.relative_to(root));record[name+"_sha256"]=digest(path)
        (d/"validated.json").write_text(json.dumps(record,indent=2)+"\n")
        print(f"validated XH={x:g} X3={y:g} Teff={teff:g} logg={logg:g}",flush=True)
        return record

    def run_model(job):
        try:
            calculate_model(job)
            return True
        except Exception as error:
            plane,it,teff,ig,logg=job
            n,x,y,directory,*_=plane
            d=directory/f"model-{it:03d}-{ig:03d}"
            d.mkdir(parents=True,exist_ok=True)
            failure={"XH":x,"X3":y,"teff_K":teff,"log_g":logg,"error":str(error)}
            (d/"failure.json").write_text(json.dumps(failure,indent=2)+"\n")
            print(f"REJECTED XH={x:g} X3={y:g} Teff={teff:g} logg={logg:g}: {error}",flush=True)
            return False

    selected=list(enumerate(planes)) if a.plane is None else [(a.plane,planes[a.plane])]
    ready=[prepare_opacity(item) for item in selected]
    # Hot isotherms are submitted first; final tables retain ascending order.
    run_opacity_jobs(ready,opacity["temperature_K"],calculate_isotherm,a.jobs)
    for plane in ready:
        finish_opacity(plane)
    if a.opacity_only: return
    jobs=[(plane,it,teff,ig,logg) for it,teff in enumerate(spec["teff_K"])
          for ig,logg in enumerate(spec["log_g"]) for plane in ready]
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        accepted=list(pool.map(run_model,jobs))
    models=[json.loads(f.read_text()) for f in sorted(root.glob("plane-*/model-*/validated.json"))]
    manifest={**spec,"format":1,"calculation":CALCULATION,"provenance":prepared,"opacity":opacity,"models":models}
    (root/"manifest.json").write_text(json.dumps(manifest,indent=2)+"\n")
    if not all(accepted):
        raise RuntimeError(f"{accepted.count(False)} rejected atmosphere models; see model-*/failure.json")
    if a.plane is None: import_grid(root/"manifest.json",root/"atmosphere.dat")


if __name__ == "__main__":
    main()
