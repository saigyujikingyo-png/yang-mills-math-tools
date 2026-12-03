# 原 Wilson 时间链接涨落与完整桥试词

**正向衔接。** [证明](../../../../scalar/shear_temporal_noise.md)的式 (1) 对所有本片空间切场和任意时间平移统一成立。对于 \(P^d z\)，得分线性组合的最佳证书占 \(\|z\|^2\) 至多 \(O(\beta/d)\)。式 (4) 给出加上时间链接控制变量后必须削去的成本。完整桥、含时间链接的切场和另有重标的微步方法分别核算。

**怀疑派核查。** 解析上界适用于偶空间盒的时间真空，结论与训练样本独立。数值部分只重放 \(4^3,6^3\) 上的普通 288 层时间圆，\(\beta=2.299188\)。每盒 12 条训练链，每链 48 帧。逐步校准原观测与两种独立实现。全部比值只作描述，未读取保留链。这里没有确认 \(r_1\) 的正信号。四元数向量场的梯度用单位球面度量，链接内积采用半迹。

**反向检验。** 对称二态链在每个固定 \(d\) 上遵守三对角得分结构，却能以越来越长的平移恢复正的方差份额。它缺少式 (3) 的时间链接噪声。原 Wilson 试词若仍属原空间得分平移，在 \(d\) 充分大时固定正份额必被排除。

**复算。** 在包含 scalar 和 slabs 的发行根目录执行。第一项只用标准库。后三项需要 NumPy，fixture 与 replay 还需 C++17 编译器。原环境为 GCC 13.3，关闭浮点收缩及树向量化。fixture 在临时目录编译。replay 重算外链，已有档案只比较不覆盖。不同机器的逐位一致性另验。

~~~sh
python3 -B -m scalar.shear_temporal_noise
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.shear_gradient_probe report
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.shear_gradient_probe fixture
OPENBLAS_NUM_THREADS=1 python3 -B -m scalar.shear_gradient_probe replay --jobs 8
~~~

首个程序覆盖 144 个四元数样例、396 个有理时间消元样例和两态反例。[精确值](exact.json) · [42 列复算](parity-report.json) · [四次独立实现核对](parity-fixture.json) · [首轮 30 列档](pilot-costs.npz) · [两次重建合成的 42 列档](pilot-parity.npz)。原十二列的二进制指纹为 212e91357e24dc9da8ba72753c54e917836d443a7406c3bd0d513621ac9ba591。观测按空间边长、链号、帧号、列号排列。每六列为三词矩阵的上三角。各组依次为原等时、原邻层、局部等时、同位置邻层、平行梯度邻层、奇偶条件积分节省的等时和邻层。

**资料核对。** 沿用 12 月 2 日的项目 48 小时公开源扫描，本轮未发现需改变这些推导的外部进展。[NIST 递推](https://dlmf.nist.gov/10.29)和[级数](https://dlmf.nist.gov/10.25)分别用于热浴协方差的两套实现。原空间得分与热浴约定接[资料侧固定版](https://github.com/saigyujikingyo-png/yang-mills-math-tools/releases/tag/masked-r0-response-2026-12-03)。时间链接的两次奇偶条件方差与本次物理尺度结论由本稿推导。
