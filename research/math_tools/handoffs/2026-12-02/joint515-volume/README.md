# 两个有限 Wilson 盒的原数与精确环证书

研究卡给出公式、归一和统计族。所有路径相对于发行包的研究根目录。近端是普通各向同性 \(SU(2)\) 的 \(4^3\times12\)，远端使用 \(4^3\) 和 \(6^3\) 的时间真空。两盒裸耦合相同，取同一物理格步与同一差分剪切定义。[工具卡](../../../CARD-joint515-volume.md)

| 归档 | 布局及用途 |
|---|---|
| joint-rows.json.gz | 五个可精确重组的有理列、两个基本面锚定、四组联合符号的完整非零赋值。原根等式由固定选根和同一个原作用重新生成。 |
| block-face-pairs.npz | 16 条训练链、32 条留出链的全平移六面互协方差，每链另有六个原裸时距校准。坐标轴为时间、空间 \(x,y,z\)、两面方向。 |
| replicas.npz | 32×192×7。每帧第一列为裸 \(W_1\)，抽中帧后六列依次为半径 1、2、3 的下端与上端交叉乘积。每四帧取第一帧，其余帧仅用于第一列。 |
| signed-midpoint.npz | 同 32×192 帧的裸 \(W_1\)，以及按 \(x,y,z\) 存储的全 64 个位移的裸及时间半圆分层 \(C_6(z)\)。 |
| large-shear.npz | \(6^3\) 的 24 与 48 层圆各 16×96×22，列与包内原 \(4^3\) 剪切归档相同。 |
| 16 份大盒原梯 | 在 scalar/mixed_paired_expansion_data/sewn/ 内，每梯 1536 帧，41 个接缝窗。使用普通 6 层到 12 层缝合。 |

冻结参数和统计族分别见 [训练与扩盒设计](design.json)、[三块副本设计](replica-design.json)、[有符号中点设计](signed-design.json) 与 [主控外链设计](../../../../scalar/shear_opposite_confirm_design.json)。所有结果可先从原数离线核对。独立的有限约束及确切概率期望不等式，与依赖平衡和整链 Student 模型的端点，在研究卡中分别注明。

~~~sh
sha256sum --quiet --check SHA256SUMS
python3 -B math_tools/tool.py show joint515-volume
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-02/joint515-volume/verify.py
lean -DwarningAsError=true math_tools/frontier_2026/Joint515Volume.lean
~~~

从种子重建各批次时可将输出放到临时目录。最后三条读取重建的数据。外场热浴与分层生成需要 C++17，归档核查需要 NumPy 和 SciPy。[来源索引](../../../CARD-joint515-volume.md)

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.shear_block_face_replay --output /tmp/wilson-515-faces.npz
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.shear_block_replicas --replay-to /tmp/wilson-515-blocks.npz
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.shear_signed_midpoint --replay-to /tmp/wilson-515-signed.npz
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.shear_matched_six --replay-to /tmp/wilson-six-shear.npz
python3 -B -m scalar.shear_block_replicas --data /tmp/wilson-515-blocks.npz
python3 -B -m scalar.shear_signed_midpoint --data /tmp/wilson-515-signed.npz
python3 -B -m scalar.shear_matched_six --data /tmp/wilson-six-shear.npz
~~~
