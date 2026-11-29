"""Named examples for the single-model real_space command line."""

CASE_NAMES = ("ssh", "majorana", "bi-h1", "bi-h3", "bi-stack",
              "aii-3d", "diii-3d", "magnetic-spin-bdg")
ALIASES = {"AIII1": "ssh", "chiral": "ssh", "D1": "majorana"}


def load_example(name, *, gap=None):
    """Return the symmetry backend, lattice Hamiltonian and case metadata."""
    name = ALIASES.get(name, name)
    if name in ("ssh", "majorana"):
        from . import ssh_and_majorana_chains as chains
        backend = chains.symmetry("AIII" if name == "ssh" else "D", gap=gap)
        model = chains.build_model(backend)
        section = "4.1"
    elif name in ("bi-h1", "bi-h3", "bi-stack"):
        from . import bismuth_d3d_h1_h3 as bismuth
        backend = bismuth.symmetry(gap=gap)
        if name == "bi-stack":
            model = bismuth.build_stack(bismuth.build_model(1), bismuth.build_model(3))
        else:
            model = bismuth.build_model({"bi-h1": 1, "bi-h3": 3}[name])
        section = "4.2"
    elif name in ("aii-3d", "diii-3d"):
        from . import nonperiodic_cubic_aii_diii as cubic
        backend = cubic.symmetry("AII" if name == "aii-3d" else "DIII", gap=gap)
        model = cubic.build_model(backend)
        section = "4.3"
    elif name == "magnetic-spin-bdg":
        from . import magnetic_spin_8_87_bdg as spin
        backend = spin.symmetry(gap=gap)
        model = spin.build_model()
        section = "4.4"
    else:
        raise ValueError("Unknown paper model: " + str(name))
    return backend, model, {"case": name, "paper_section": section, "model": model.name}
