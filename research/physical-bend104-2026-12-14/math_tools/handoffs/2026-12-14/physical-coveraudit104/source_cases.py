"""Type-check localized statements from the pinned YM files, with new proofs.

No original tree is modified. The script excerpts fourteen public signatures,
two definitions and two private matrix tests. Output lives in a temporary file.
"""
import re


def source_cases(ym):
    texts = {}
    names = []
    body = [
        "import Cover", "noncomputable section", "set_option autoImplicit false",
        "namespace YM.CoverAudit", "open Gauge LinearMap Set",
        "open scoped InnerProductSpace Matrix.Norms.Frobenius", "variable {G : Gauge}",
        "variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]",
    ]

    def text(path):
        if path not in texts:
            texts[path] = (ym/(path+".lean")).read_text()
        return texts[path]

    def header(path, name):
        start = re.search(r"^(?:theorem|lemma) "+name+r"\b", text(path), re.M).start()
        orig = text(path)[start:].split(":= by", 1)[0].strip()
        if "G.Simple" not in orig or len(orig) > 500:
            raise ValueError((path, name, orig))
        return orig.replace("G.Simple", "G.Joint")

    def prove(path, name, proof):
        body.append(header(path, name)+" := by\n  "+proof)
        names.append(name)

    def definition(path, name):
        body.append(next(s for s in text(path).splitlines() if s.startswith("def "+name+" ")))

    def center(var, hyp):
        return (f"apply h.center {var}\n  intro z\n"
                f"  have hd := Gauge.Joint.velocity z {var}\n"
                f"  simp_rw [{hyp}] at hd\n"
                "  exact hd.unique (hasDerivAt_const ..)")

    on = "Next/STATIONARY/Joint/OnShell"
    prove("Push/FINITE_DETECTION/NoLinear", "center_trivial", center("y", "hy"))
    prove(on, "color_fixed_at", center("x", "he"))
    prove(on, "color_fixed",
          "have hp (x y : G.Color) : F (G.ad x y) = 0 := by\n"
          "    have hd := F.hasFDerivAt.comp_hasDerivAt 0 (Gauge.Joint.velocity x y)\n"
          "    change HasDerivAt (fun t : ℝ => F (G.adjoint (G.lieExp (t • x)) y)) _ _ at hd\n"
          "    simp_rw [he] at hd\n"
          "    exact hd.unique (hasDerivAt_const ..)\n"
          "  have hh := h.linear_zero F.toLinearMap hp\n"
          "  exact ContinuousLinearMap.ext fun x => LinearMap.congr_fun hh x")
    stress = "Push/STRESS_FLUX/Color"
    prove(stress, "linear_zero", "exact H.linear_zero l hl")
    # The original statement of bilinear_real is false for multiple sheets.
    # Use the full-group premise of its caller.
    br = header(stress, "bilinear_real")
    infinitesimal = "∀ x y z, B (G.ad x y) z = - B y (G.ad x z)"
    if infinitesimal not in br:
        raise ValueError("bilinear_real premise")
    br = br.replace(infinitesimal, "∀ g x y, B (G.adjoint g x) (G.adjoint g y) = B x y")
    body.append(br+" := by\n  exact H.real_scalar B hi")
    names.append("bilinear_real")
    prove(stress, "bilinear_invariant",
          "have hp (l : ℂ →ₗ[ℝ] ℝ) : l (B x y) = ⟪x,y⟫_ℝ * l (B e e) := by\n"
          "    obtain ⟨c,hc⟩ := bilinear_real H (B.compr₂ l) (fun g i j => congrArg l (h g i j))\n"
          "    change (B.compr₂ l) x y = _ * (B.compr₂ l) e e\n"
          "    rw [hc,hc,real_inner_self_eq_norm_sq,he,one_pow,mul_one,mul_comm]\n"
          "  apply Complex.ext\n"
          "  · rw [Complex.smul_re]; exact hp Complex.reCLM.toLinearMap\n"
          "  · rw [Complex.smul_im]; exact hp Complex.imCLM.toLinearMap")
    loop = "Push/LOOP_COEFFICIENT/Color"
    prove(loop, "no_functional", "exact h.linear_zero L hi")
    prove(loop, "scalar_form", "exact h.real_scalar B hi")
    mx = "Next/MAXWELL/Simple"
    definition(mx, "irreduc₂")
    span = "exact h.perfect _ fun a b => Submodule.subset_span ⟨a,b,rfl⟩"
    prove(mx, "ad_span", span)
    prove(mx, "invariant_two", "exact h.real_scalar B H")
    uv = "UVNext/FREE_STRESS_CERTIFICATE/Color"
    definition(uv, "brackets")
    prove(uv, "generates_color", span)
    prove(uv, "real_color_form", "exact h.real_scalar B hi")
    weak = "Extra/WEAK_SCALING_ACTLAW/Color"
    prove(weak, "commutators", "exact h.perfect _ fun a b => Submodule.subset_span ⟨(a,b),rfl⟩")
    prove(weak, "real_invariant", "exact h.real_scalar B hB")
    for path, name in [("FullVolume/Scalar","can_cost"),("Extra/MULTISOURCE_TRAJECTORIES/Collision","actual")]:
        line = re.search(r"^private (?:theorem|lemma) "+name+r"\b", text(path), re.M)
        snippet = text(path)[line.start():].split("\n\n",1)[0]
        if snippet.count("h.1") != 1:
            raise ValueError(name)
        body.append(snippet.removeprefix("private ").replace("G.Simple","G.Joint").replace("h.1","h.matrices"))
        names.append(name)
    body.append("end YM.CoverAudit")
    body.extend(f"#print axioms YM.CoverAudit.{n}" for n in names)
    return "\n\n".join(body)+"\n"

