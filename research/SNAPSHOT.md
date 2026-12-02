# Four-dimensional Wilson Yang–Mills research snapshot

The [complete research ledger](README.md) links to all numbered stages in this snapshot. The archive also includes standalone and unnumbered work, mathematical derivations, lemmas, Lean sources, counterexamples, numerical certificates, source code, plots and experimental records.

This is a dated research record. Mathematical implications retain their stated hypotheses. Fixed-lattice, statistical, synthetic and continuum results retain their original scope. The four-dimensional continuum mass gap remains an open target. [Clay problem description](https://www.claymath.org/yangmills/) · [October construction and assessments](https://github.com/yang-mills-group/YM)

## Reading and verification

- [Supplement for stages 323–328](math_tools/CARDS-323-328.md)
- [External source review and company-model research methods](math_tools/handoffs/2026-12-02/README.md)
- [Frozen baseline and data assets](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/research-snapshot-2026-12-02)

- [Stage ledger and results](README.md)
- [Tool guide and Lean audit](math_tools/README.md)
- [Recent Ward overlap criterion](scalar/ward_overlap_tail.md)
- [Source and literature handoff](math_tools/handoffs/2026-12-02/README.md)
- [SHA-256 manifest](SNAPSHOT-MANIFEST.json)

This branch preserves the documented research layout under this directory. Run old example commands from this directory and use the pinned packages listed in the repository root. The snapshot omits runtime credentials, program caches, private operational settings, the nested public checkout and its duplicate ZIP. Some data archives retain interrupted experimental output with a .tmp suffix for provenance. Treat such entries as partial measurements.

Large numerical files are supplied as numbered TAR assets under [the corresponding GitHub release](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/research-snapshot-2026-12-02). From this directory, verify the archives, extract each TAR here, then verify the restored tree.

~~~bash
python3 -B verify_snapshot.py
python3 -B verify_snapshot.py --archives /path/to/downloads
tar -xf /path/to/downloads/wilson-data-01.tar
# Repeat the tar command for all numbered assets.
python3 -B verify_snapshot.py --complete
python3 -B -m unittest discover -s math_tools -p test_math_tools.py -q
python3 -B math_tools/tool.py lean
~~~

The package preserves original project attributions and references. [MIT license](LICENSE)
