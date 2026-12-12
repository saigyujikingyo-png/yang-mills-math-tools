# 第 54 轮分析侧补篇　从一条空间行到三维热熵

**主要结果。** 在原 Wilson 的每个群上，沿用[第 54 轮 §1 的有界低窗代理和各相覆盖](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/94234b23ef0afc8e517051a7aa1ead2fdede31cb/research/thermal-entropy-2026-12-12/math_tools/handoffs/2026-12-12/thermal-entropy/ENTROPY.md)。若有一个支撑相在 \((0,g)\) 有谱，令 \(L(t)=\log Z(t)\)，\(Z(t)\) 是同一空间立方、同一裸参数、按真空归一的完整短圆热迹。存在 \(c_g>0\)，沿原构造先细化再扩盒的次序有
\[
              S_2(t)\ge L(t)\ge c_g\min(R,\ R^3 e^{-gt}),
                         \qquad 0<t\le R/2.
\]
对 \(t\sim C\log R\)，沿原二重下极限若二阶热熵的增长幂 \(\delta<1\)，则所有支撑相的谱隙至少为 **\((3-\delta)/C\)**。例如 \(C=6,\delta=1/2\) 得 \(5/12\)。同一假设在第 54 轮给 \(1/4\)。即使只有 \(S_2(t)=o(R)\) 也得 \(2/C\)。

**这仍是条件推论。** 真实各向同性弱裸耦合的热熵上端未得。各项是分析推导与有限核验，尚待独立审阅。没有从固定盒读数或强耦合的格点常数推出连续质量。

## 可另测一个矩形

取 \(F(y,z)\) 为普通 Wilson 未归一对数配分，另两边不变、均为 \(R\)。设
\[
 \mathcal H(R)=F(R/2,2R)-F(R,R).
\]
矩形和短圆都按原完整转移取全迹。下表的各项在同一体积和细化子列上取。

| 可用上端 | 各支撑相谱隙下端 |
|---|---|
| \(S_2(t)\le R^{\delta+o(1)}\)，\(\delta<1\) | \((3-\delta)/C\)，无需另取矩形 |
| 另有 \(\mathcal H(R)=o(R)\) | 可放宽到 \(\delta<2\)，下端仍为 \((3-\delta)/C\) |
| \(\mathcal H(R)=o(R)\)，另有 \(L(s)=o(R^2)\)，\(s=R^{\lambda+o(1)}\le R/4\) | 对 \(\delta<3-\lambda\)，下端为 \((3-\lambda-\delta)/C\) |

第二行由 \(L(t)\ge c_g\min(R^2,R^3e^{-gt})\) 得到，形状成本足够小即可。第一行用 \(0\le\mathcal H(R)\le S_2(R/2)\le2L(t)\) 消掉矩形条件。第三行让平面间隔与所测热时长分开。\(L(t)\le S_2(t)\le2L(t)\)。这里增长幂按 \(\log(1+S_2)/\log R\) 读。中性热熵也可作上端输入，因为正扭转下 \(L(t)\le L_0(t)+\log|\Gamma|\)，\(\Gamma\) 为有限的三向中心作用群。矩形本身用普通配分。

## 最短复核路径

1. [DIAGONAL (1)–(4)](DIAGONAL.md) 在 \(y=\pm d\) 的一对镜像行，沿 \(z\) 每隔一条斜带放一个位置。斜切 \(y+z\) 使每带至多一项。复制后镜像会交换 \(y,z\)，所以开始时必须有两个方向的差。回到 \(y\) 轴，用各空段长度选择 Schatten 指标，混合复位移的导数逐位置付费，等体积矩形只付一次。
2. [ROUNDING (5)–(8)](ROUNDING.md) 原周期一般不能等分成所需带宽。只为比较向外加不足 \(8ma\) 的两段。先固定 \(R\) 再取格距极限，支付有界但可随 \(R\) 急剧增长的误差常数。
3. [LABELS (9)–(14)](LABELS.md) 给 \(M\asymp R^3/(1+s)\) 个位置加弱符号。整面之间用两空弧的真实核，面内逐行用镜面两副本。得到每位置的平均旧预测平方上端，含 \(L(s)/R^2\)、\(\mathcal H(R)/R\) 与可任意小的固定项。只在面边际上用行反射。
4. [THERMAL (15)–(22)](THERMAL.md) 同圆两片上的预测波构造试态，短圆热熵按 \(M t e^{-gt}\) 下控。取 \(s=t\)，平面数中的 \(1/t\) 由熵增中的 \(t\) 补回。全程留意两端不同长度的移动。
5. [TEST](TEST.md) 给普通斜圆、对角反射、轴凸性的负对照，给出来源和有限核查范围。[工具卡](card.json) 列出正向接法与质疑项。

**下一条原作用目标。** 可用[同一短圆的两片或四片条件力](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/f006d4cbb377687b24a34f70720548eb6d775ec7/research/entropy-forces-2026-12-12)给 \(L(t)\) 的上端。另有 \(S_2(R/2)=2F(R/2,R)-F(R,R)\)。若有 \(S_2(R/2)=o(R)\)，第二、三行也免测新矩形。反向不成立的算例见 [TEST §4](TEST.md)。

## 离线复算

从独立包根目录执行。Python 3.10 以上与 NumPy 足够，不读外部档案。

~~~sh
sha256sum -c SHA256SUMS
cd math_tools/handoffs/2026-12-12/diagonal-entropy
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -I -B check.py
python3 -I -B torus.py
~~~

应分别复出 [基础有限检查](RESULTS.txt) 与 [斜圆整数及条件读数](TORUS.txt)。不包含新的生产链。
