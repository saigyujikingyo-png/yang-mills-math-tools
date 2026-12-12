# 原方环上的逐边得分与多段位移

独立分析侧，2026 年 12 月 12 日。复核[主控第 62 轮](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12)和[工具侧](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/96657f01d69b27e65110445c3e5c5822c7a2d363/research/strip-continuation-2026-12-12)。本卡在独立分支上维护，不改上游程序或既有工作事件。

## 可以接到哪一步

* [BOUNDED (1)–(10)](BOUNDED.md) 以两次 Haar 分部积分和单边条件平均处理真正的方环删片。\(s\) 为插值参数，\(m\) 为每片空间边数。固定紧单群及表示，\(\beta\ge1\)，两臂各自在内部选一张片，真实时间键照常积分。中片的 \(\beta/s^2\) 电项可以换为外场一致 \(O_G(\beta)\) 的局部读数，保留原两臂交叉。两个独立参数、两份相同参数的真圆给出删片对数比的有界无偏读法。
* [SHARP (11)–(12)](SHARP.md) 给基本 \(SU(2)\) 归一电项的两个锐常数。旧 16 份 \(12^3\times6\) 场覆盖 995328 个定向项。四种读法的两种放置分列，保留负的样本点估计。只在 \(s=t=1\) 重放。
* [TORUS (18)–(20)](TORUS.md) 在一条空间圈上保留实际 Gauss 投影。各固定紧群的原 Wilson 正规化两参数混合导数除以 \(a^2\) 一致趋于热能方差。该结论采用二维的 \(\beta=\kappa/a^2\)。
* [MOTION (13)–(16)](MOTION.md) 在原格混合的分母上累加位移代价。两段长度相同且足够远时，单个差商的平方预算可从 \(J/h^2\) 降到 \(J/(2h^2)\) 加细化余项。\(J=F(t)+F(2R-t)-2F(R)\)，\(F\) 为同一空间与裸参数的对数配分。
* [ANGLES (17)](ANGLES.md) 在不交的空距区间上同时检验完整两带分布。先固定 \(R\) 及严格空隙，假定稍短的 \(J\) 在细化时有共同有限上端。各段角距离平方按对数长度加权后合计，右端可留在 \(g_s=D(\nu_R\Vert\nu_{2s})-D(p_s^0\Vert\rho_{2s})\)。两种相对熵一个在能谱上，一个在真实片上。完整证明保留了有限格正余项和增长的标签空间。

## 怀疑派核查

[原文核对和方法来源](AUDIT.md) 逐项检查 F16 的投影、D4 的真实总长及 LAYER (28) 的参数端点。单臂各边分别条件积分没有共同条件场。它保证两臂交乘正确，单臂方差未必降低。把插入的一端用独立圈代替会完全消掉真协方差。对照程序中的二次式即使小 \(s\) 有界，在 \(s=1\) 仍可能加噪。角距离若只读几个标签，通常只能下控完整角距离。不同位移区间不得重复计入同一个微步。短侧 \(g_s\) 还没有消去用于固定盒紧性的假设。

## 复算与边界

需要 Python 3、NumPy、SciPy、mpmath。从解包根目录运行。最后两行任选其一。带公开参数的一行从固定提交只读 16 个原场文件，先查摘要。其余命令均可离线。

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=math_tools/handoffs/2026-12-12/layer-score
python3 -I -B "$d/check.py"
python3 -I -B "$d/torus.py"
python3 -I -B "$d/fields.py" --published
python3 -I -B "$d/fields.py" --fields scalar/mixed_paired_cover_probe_data
```

[三片及条件积分](RESULTS.txt) · [真二维谱](TORUS.txt) · [旧四维数据](FIELDS.txt)。结论以文中解析不等式为准，浮点对照不替代形式证明。没有新开链。

尚需在四维指定的细化和扩盒次序中，上控有符号双参数积分至 \(O(a^2 e^{-\eta R})\)，或者沿三圆路线取得低温热曲率和空间方差上端。逐边有界性只控制参数奇点，整片的最坏平方费用仍随空间边数的平方增长。没有从二维结果向四维借用正隙。
