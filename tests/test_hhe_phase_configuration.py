"""Reject inconsistent phase references before loading material tables."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

executable = Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory(prefix="ember-phase-config-") as temporary:
    work = Path(temporary)
    source = work / "unused.dat"
    source.touch()
    base = dict.fromkeys(("eos", "opacity_low", "opacity_warm", "opacity_bridge",
                          "opacity_hot"), str(source))
    base.update(version="1", eos_hhe_phase="equilibrium")
    selected = dict(base, eos_ion_quantum="liquid_bc22",
                    eos_cold_helium="mixture_softmin", eos_hhe_mixing="pc13",
                    eos_hydrogen_crystal="reduced_classical",
                    eos_metal_liquid_continuation_gamma="200")
    phase_cases = [dict(base, eos_hhe_phase="unknown"), base,
             dict(selected, eos_hhe_mixing="linear"),
             dict(selected, eos_hydrogen_crystal="full"),
             dict(selected, eos_metal_liquid_continuation_gamma="175")]
    cases = [(settings, "eos_hhe_phase") for settings in phase_cases]
    cases += [(dict(base, eos_hydrogen_layer="unknown"), "eos_hydrogen_layer"),
              (dict(base, eos_hydrogen_layer="liquid"), "eos_hydrogen_layer"),
              (dict(selected, eos_hydrogen_layer="liquid",
                    eos_dense_hhe_transition="none"), "eos_hydrogen_layer")]
    cases += [(dict(selected, eos_trace_quantum_extension=value), "eos_trace_quantum_extension")
              for value in ("-1", ".5", "2")]
    cases += [(dict(base, eos_hhe_phase="same_composition", eos_trace_quantum_extension="1"),
               "eos_trace_quantum_extension")]
    cases += [(dict(selected, eos_ionic_model="unknown"), "eos_ionic_model"),
              (dict(base, eos_hhe_phase="same_composition", eos_ionic_model="pc13"),
               "eos_ionic_model")]
    cases += [(dict(settings, eos_crystal_continuation=value), "eos_crystal_continuation")
              for settings, value in ((base, "on"), (selected, "on"),
                                      (selected, "unknown"),
                                      (dict(selected, eos_cold_helium="liquid_mixture"), "on"))]
    cases += [(dict(selected, eos_hhe_proton_polarization="unknown"), "eos_hhe_proton_polarization"),
              (dict(selected, eos_hhe_proton_polarization="melting_matched"), "mixed_solid_extension")]
    cases += [(dict(selected, eos_enriched_core="unknown"), "eos_enriched_core"),
              (dict(base, eos_enriched_core="warm_liquid"), "eos_enriched_core")]
    cases += [(dict(selected, eos_enriched_core="separated_crystals", eos_core_ion_spacing=value),
               "eos_core_ion_spacing") for value in ("-1", ".01", "nan")]
    cases += [(dict(selected, eos_core_ion_spacing=".0001"), "eos_core_ion_spacing")]
    cases += [(dict(selected, eos_enriched_core="separated_crystals", eos_core_electron_spacing=value),
               "eos_core_electron_spacing") for value in ("-1", ".001", "nan")]
    cases += [(dict(selected, eos_core_electron_spacing=".000025"), "eos_core_electron_spacing")]
    for index, (settings, expected) in enumerate(cases):
        config = work / f"case-{index}.txt"
        config.write_text("".join(f"{key} {json.dumps(value)}\n"
                                  for key, value in settings.items()))
        output = work / f"run-{index}"
        result = subprocess.run([str(executable), "--lifetime", str(config),
                                 "1", str(output)], capture_output=True,
                                text=True, timeout=10)
        assert result.returncode == 1, result
        assert expected in result.stderr, result.stderr
        assert not output.exists(), "Rejected configuration left a run directory"
print("Invalid H/He phase and cold-layer configurations rejected before reading material data")
