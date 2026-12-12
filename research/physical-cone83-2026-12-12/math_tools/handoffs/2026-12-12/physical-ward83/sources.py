"""Optionally verify the cited Lean snapshots. Takes no network actions."""

from hashlib import sha256
from pathlib import Path
from re import findall
from sys import argv


REVISION = "3456e5e75cf8d4cd558955a5c7638fba2d68f464"
MANIFEST = """
c1542c816cd42d23448b66b4cb021c7f3bdad64b64f1c643dde27147ce0c3233 PublicWilson.lean
2b0bf6ec2ec7c7031a7d7741373c8edd0829121038da7b9a1bd0618aef29360b YM/Bid/Loan.lean
a79431dc953e99858adc999b155396c150d96b4963f24fe4ab0af5cd80ae331b YM/Climb/Cells.lean
287f1914a69c27519036b9d51395aa0fe1f0899b9d7b0e8699cbfbd5110bfa1a YM/Euclid/Null.lean
a442cd3240a1500e3da8000cf6656d22578f9739ba221b5fa23af77b66c287e8 YM/Euclid/Stress.lean
a0b12078772dbe3b7941db4460a6bf4dbb9cc22bca6bde37958dd611e4d33f27 YM/EveryPhase/Extension.lean
6bf75fd108a3d892ef2030da77f0cde935d4b597056e82cb4e6a90a1fbd51d68 YM/Extra/SOURCE_HISTORIES/LocalDebt.lean
9cd6416bf64c4dc0d57e08fe71415c0fc85fb4c48885e07913ff1a613e3d5fd7 YM/Extraction/Pairs.lean
a5fe5797a9e10a89c07aa35e8c249d20d198eefce8c8ef505b734ab15d984d12 YM/FullVolume/Hits.lean
ddcec78fb024b75afc15a0b16dac58f2b626f22ea935641307e8af421835075e YM/FullVolume/Profiles.lean
faa6b557ab8461355577215b08a6fb3c1a74156407d3fca377165bd5c1074efa YM/FullVolume/Sluggish.lean
29bd3844ae1c7fdc219eb1be045001cd418c34ec408b19d9c2ff1498ecd028a1 YM/Gauge/Chart.lean
800d00fc9afb8f5bd4591a55dd3664454074802f183dffbc7002169672dd54c4 YM/Gauge/Lie.lean
6f711c96a30764ead7e4ceced4fd76a18c3ee307879945699b5059f3361a59d8 YM/Gauge/MatrixGroup.lean
08c2d44c7ad9addddbcd655123df404fd94c28fbc9de1c79717a4d62b628a600 YM/Independent/Core.lean
7c8d6cee7ae29f28997a0ab1cca98ac17cd58661639cfc7ee10634668c0b6612 YM/Labels/Basis.lean
05a9e49c7edd87531abe476baf1d956b1f908498066d888c8d3ba51472e1c3e9 YM/Labels/Reference.lean
4b219fa672d7b4e1935a1b077e4ce2499cac84517f85b3a4155b32450744b942 YM/Maxwell/PotentialKernel.lean
e35b6f2cac06e17b8715ab73a8b8b0c3a00fec91065ab3a82b0bbdd5340ec3ff YM/MergeProof/Badlands.lean
30f64eb4c2c2032fde8b17b4dbf866eb3b8715f8d5c97e344279f854826b9bbf YM/MergeProof/Biscuit.lean
a57bf532f272842f7585fe0384900408061a2d0da97a571e79073a99aaad33e9 YM/Next/UV_STRESS/Rates.lean
dc710c47a991b8bc08daf0bd12f675e0e2e92c849c298bd18d57872d3b9859ad YM/Nonperturbative/Continuum.lean
d709d0d7b084d95834670dd9d04414b88b9562cd164675807865c6637164f4b0 YM/OPE/Columns/Accounts.lean
01149a97c00bba3847151723c6f1f46aff56d76b6519f9a1b2990a80b7eae9b2 YM/OPE/Log/Plans.lean
84ad71416c3745052b8b6543cc58183b496dea13921a85fe77bfa561b38b7a44 YM/OPE/Replicas/Budget.lean
6d381175a02f78438995b7835a567915bf2ef17c6e869449587e1e4def49ea1e YM/OPE/Rough/Factory.lean
6f0f1e1465f5365231fe7f7749df7ae7c8c7357dfa971c554cf43794fd379c5e YM/Phase/Mixture.lean
a4bfdd5d9591020213e7a605a316b6a532f320cfb1416ad07649e6e88a577655 YM/Push/RELAY_DIFFERENCE/Matching.lean
f2e62404fde7feac52c2971052d562f283a0b7ed6a6c79e59cba9da1b51930f6 YM/Push/RELAY_DIFFERENCE/RawTop.lean
12586279f99c02f9af79dbfdaf07499bf226827a898fde2194c202ad3ae5cbfe YM/Push/STRESS_FLUX/Polynomial.lean
f8de63bddc4e08350cd6fbd632f73568365d07d76c3a0bcee242c62fba91399b YM/R2I/Campaign/Accepted.lean
ab604669cec205cd92020d34e4e672417ab40a0f484621067803548ba7bf81f6 YM/RG/History.lean
1f7628906da0c442610b792d3fc85d8d20eaa95fd5334254d6e0ed4864b98c9e YM/SharpGram/Prices/FirstFloor.lean
bb1295924e7ddf502d1b7a04b8eec3d86de3a347eba813e5b0535a88353ae353 YM/Source/Construction.lean
50a2e303c4d0241d9817fb6493e83fc485f4d77cd70dfa3f416235a7f315ab6f YM/Source/Insertion.lean
2e7ebd865c39abed042e8f8e8e5e5b8be0e1b4dfaf564d6eb21bb2e5f5db45f7 YM/Source/Local.lean
07e85b6dd3719a7cc595bf711ca1e4cb86db30ee39aff3188a95fc8621f15b5a YM/Spec/Closed.lean
adf61bde674cd93e0980541b474e552441998320595a57b9bbbba0f1bf67c59c YM/TraceExtension/Atlas/Global.lean
5234c39afac3010e7e3e46ab25376a0e3e090326e4fbb912ff2cbcbc0f98ca7a YM/TraceExtension/Atlas/Horns.lean
1da09561eb515cdc0f648307fcd3f358d5f751ee1539833e25b11ba287f4e654 YM/TraceExtension/Atlas/Move.lean
59eb3bb82c53dff0e719f59fb5a0759d1cbe89540090b0e602b4ed2f1788262d YM/TraceExtension/Atlas/Pilot.lean
fc2051a5a73f88bc904eb4579bfeb6c1ee63c0b93bcf089993ceb22d827c65c6 YM/TraceExtension/Atlas/Purse.lean
a35b0ebdd9629ef3055273dcab104ae2539b7f93d1c36ab19d100618adb473ef YM/TraceExtension/Atlas/Sink.lean
9fcf76d5bedac8c30eb480906c946121a8daf5089ef130a58443bff2a5dd4e06 YM/TraceExtension/Chart/Auth.lean
3c7b8392a43aca361191155f37a935e97d12b5ef9a5eed7f7b32428d95b43309 YM/TraceExtension/Chart/Nectar.lean
d6475137b9a0d6fb6c93954030b46b5fa0ad380934b2cc3163caeb44b4bc7bf2 YM/TraceExtension/Chart/Stage.lean
cbc593717e66e020f99dacc87981524884031340fb56a354ad6116943a5d42d5 YM/TraceExtension/Endpoint.lean
8356a610db19a2641c502caafc628dc27339c79f9d318c992b8c8628ecd2fba7 YM/TraceExtension/Foundation/Constant.lean
92bc0d67ef47833fd007cc26f3394814fcd2fecfedfa5bd70587caa7cf8baa43 YM/TraceExtension/Foundation/Dilate.lean
e913bbcb08a51fb5167a7a6996b2029184851ed8fc53e2bc89ed860fd7c7e2da YM/TraceExtension/Pith/Wall.lean
d2dd42a43305c1729ca39c7fb768a4cb08e0efc3df60de69a68723bccdc236c0 YM/TraceExtension/Prom/Zoom/Boats.lean
1c4d2ebb51fcc4cdd3e6d3d620da64e40c0ac782cb2f1cebb8d037e8194fca2e YM/UVNext/FREE_STRESS_CERTIFICATE/Certificate.lean
57abaaa6f0b1086f2110fa2723ddd80075911c2d2b88697b39d13a90f0eefa4d YM/UVNext/FREE_STRESS_CERTIFICATE/Planes.lean
5854f55fa18ed8eef26402e1ec61adae0568b39b3a9598dc8a5939550b877f1e YM/UVNext/FREE_STRESS_CERTIFICATE/Size.lean
8ed074914398a6fe8202cd4bf6ed72e1d8d5263375269c67dc7da1df91bd365c YM/Wilson/Law.lean
0d3114ccf35ff5a8aac938cb135e18e7b61c37a3dbd57f6d22d31c5beda41f14 YM/Work/D01.lean
"""
EXPECTED = dict((p, h) for h,p in (line.split() for line in MANIFEST.splitlines() if line))
CITATIONS = {}
for document in Path(__file__).resolve().parent.glob("*.md"):
    for name, low, high in findall(REVISION + r"/([A-Za-z0-9_./]+\.lean)#L(\d+)(?:-L(\d+))?", document.read_text()):
        if not 0 < int(low) <= int(high or low):
            raise ValueError("invalid citation in " + document.name)
        CITATIONS[name] = max(CITATIONS.get(name,0), int(high or low))

if set(CITATIONS) != set(EXPECTED):
    raise ValueError("citation manifest differs " + str(sorted(set(CITATIONS)^set(EXPECTED))))
if len(argv)==1:
    print(len(EXPECTED), "cited paths in manifest at", REVISION)
    print("Pass the pinned source root to check byte digests")
elif len(argv)==2:
    root = Path(argv[1])
    for name,expected in sorted(EXPECTED.items()):
        body = (root/name).read_bytes()
        if sha256(body).hexdigest() != expected:
            raise ValueError("SHA256 differs for " + name)
        if len(body.splitlines()) < CITATIONS[name]:
            raise ValueError("line range exceeds file in " + name)
    print(len(EXPECTED), "pinned files and line ranges verified at", REVISION)
else:
    raise SystemExit("Usage: python3 -IB sources.py [PINNED_SOURCE_ROOT]")
