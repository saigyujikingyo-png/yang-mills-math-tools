# 第 88 轮　普通局域谱、绕圈重数与横向无上限的通量能量

本目录始终用[十月固定构造](SOURCES.md)的同一原 Wilson 历史、同一实际局域词及先细化再扩盒的提取。结论分为原提取的局域谱比较和附加短迹前提下的通量估计。**指定参数的普通短迹上端尚未证明。各支撑相的共同正质量隙仍未解决。**

## 可以直接使用的局域谱比较

记 \(G^\circ=H,\ F=G/H\)，\(k\) 是所取 \(H\) 中心覆盖核的阶，\(g=|\mathcal C\cap H|\)，\(\mathcal C\) 是选定的有限中心子群。取
\(D=|\operatorname{Hom}(\mathbb Z^3,F)|\, k^3g^3\)。十月规定的每个紧矩阵群都可用，包括不连通情形。\(T\) 是普通 Wilson 时间转移，\(\Pi\) 在空间片上保留修补后三条空间绕圈平凡的中心轨道，同时取电中性。令 \(K=\Pi T\Pi\)，分母仍为普通圆的 \(Z=\operatorname{Tr}T^{Rd}\)。

* [PHASE (T23)](PHASE.md) 证明压缩表每个局域极限都是原真空相表的加权混合，其相权满足 \(D^{-1}\le h\le1\)。原相若唯一，归一后的全体分离词相同。一般只保证相支撑相同。基本 \(SU(2)\) 取全中心时下界为 \(1/8\)。
* [SPECTRAL (T29)–(T34)](SPECTRAL.md) 给出每个正能开窗的等价检测。宽 \(b\) 的局域带插入 \(B_V\) 在 \(K\) 的本征基上给的跃迁测度为
\[
       \frac1Z\sum_{i,j}\lambda_i^{(R-2b)d}|(B_V)_{ij}|^2
                        \delta_{(\lambda_j/\lambda_i)^d}.
\]
  它的极限被原局域热谱测度及其 \(1/D\) 倍上下夹住。能量变量为 \(E_j-E_i\)。一个孤立的全圆小根、带符号的磁反射重数、不同表的能量差都不能据此读作局域正谱。
* [COHERENCE (T103)](COHERENCE.md) 允许在热圆对面放任意正收缩，即使与转移不对易，未归一局域极限仍由原相的子混合给出。[MIX (T118)–(T120)](MIX.md) 用一族和恰为热矩阵的正矩阵，同时按迹范数逼近全部固定局域词的夹心矩阵。逐能级行的局域谱在热权平均的一范数中也有同一相分解。极小热权的稀有行不享有逐行断言。
* [CUBIC (T112)–(T116)](CUBIC.md) 只保留普通电中性与空间立方体群的平凡表示就能检测全部局域正能开窗。基本 \(SU(2)\) 的共同相权下界为 \(1/384\)。借助空间动量的自由轨道，还能把终端改为任一立方体不可约表示。相应局域读数也须作表示投影。

## 热迹前提下的两个加强

这里的 [PLATEAU (66)](../physical-scale88/PLATEAU.md) 要求同一张普通实形状表在 \(S_j/s_j\to\infty\)、\(S_j\to\infty\) 的一列立方空间上，真空归一的 \(s_j\) 时迹有有限下极限。它是额外的定量条件。以下涉及 Lagrange 子群的结论采用连通群，覆盖中心 \(C\) 为有限循环群或 \(\mathbb F_2^2\)，覆盖核为 \(A\)，可见中心为 \(\Gamma=C/A\)。

**真空相上的整数。** [SPLIT (T126)–(T131)](SPLIT.md) 使用同一个局域镜对的两个切口，迫使低能局域矩阵保留 \(v=\lim e^{-RE_i}\) 的每个正值子空间，也不连接零权余项。原方体上各真空相各自具有 [ARITHMETIC (T132)](ARITHMETIC.md) 的整数 \(a_L^\xi(v)\)。权重为 \(v\) 乘这些重数。第二层固定形状的低根整数 \(k_0\) 给出
\[
          |X|\le |\Omega|\le\lfloor k_0/r_*^3\rfloor,\qquad
    r_*=\min_{L=L^\perp}|L\cap(A\oplus A^\perp)|.
\]
在循环情形 \(r_*=\gcd(|A|,|\Gamma|)\)。若 \(k_0<2r_*^3\)，只有一个支撑真空相。基本 \(SU(2)\) 若 \(k_0<8\)，所有非平凡普通电角色的局域相权都消失。\(SO(3)\) 在同样门槛下修补六周期集中在零类。这里对角位置的 \(v\) 未被先验取成一。

**绕圈的最佳统一下界。** 记 \(a\in C\oplus\widehat C\) 为沿 \(x\) 的电角色与垂直 \(yz\) 面的磁周期这对标号，书写次序为磁、电。若 \(a\) 不属 [FROZEN (46)](../physical-flux88/FROZEN.md) 的任一活跃 Lagrange 子群，则 [WIDE (T136)](WIDE.md) 得到
\[
         e_a(x;y,z)=\min_{u,v}E_{(a,u,v),1}(x,y,z)
                    \ge\beta x\qquad (x,y,z\ge S).
\]
\(S,\beta>0\) 不随横截面增长，所有能量相对同一普通首根。证明从固定长宽比上线性指数起步，先以对 \(t,x\) 双线性的压强减法同步加倍，再按普通首根归一并只加倍时间，允许任意大的 \(y,z\)。[SHARP (T151)–(T157)](SHARP.md) 证明每个非空块在固定横宽的长绕圈斜率存在且有限，且
\[
 \lim_{S\to\infty}\inf_{x,y,z\ge S} e_a(x;y,z)/x
   =\lim_{S\to\infty}\inf_{y,z\ge S}\lim_{x\to\infty}e_a(x;y,z)/x
   =\Sigma_a .
\]
这里 \(\Sigma_a\) 是 [RATE (79)](../physical-flux88/RATE.md) 的最坏横向面积指数，允许无穷。[SHARP (T158)–(T160)](SHARP.md) 给普通首根归一热迹在横向对数时长后的面积上端。有限 \(\Sigma_a\) 时，允许 \(S\le y,z\le L S^2\) 已可把全宽度的有限门槛下确界逼近到 \(O_L((\log S)/S)\)。没有认定所有固定比例的极限相同。没有证明原表必有禁用标号，也未推出任意矩形 Wilson 环的面积律。

## 其余推导与反向对照

|入口|可复用的量与边界|
|---|---|
|[CUT](CUT.md)、[SLAB](SLAB.md)、[TANGENT](TANGENT.md)、[PAIR](PAIR.md)|单片判定、板内传输、非负事件的角色系数、带符号反射比较。偶数个镜对不能直接套用奇数个镜对的差分。|
|[TWIST](TWIST.md)、[LINK](LINK.md)、[LIFT](LIFT.md)|真实磁电插入及提升通量的相权。基本 \(SU(2)\) 的普通局域谱等于一张磁表加两倍对应负电项，后者只取同一电荷内的跃迁。|
|[REFLECTION](REFLECTION.md)、[BLOCKS](BLOCKS.md)|无二阶提升的磁三角在 \(y,z\) 等长时有与 \(x\) 补偿平移对易的八阶群。极限热根逐平移特征按八重计，有限格给簇及误差。两条磁边时，换轴可能有固定提升。|
|[SLOW](SLOW.md)、[PRESSURE](PRESSURE.md)、[HOLES](HOLES.md)|零能子空间、局域能差和分扇区检测。可分别移动能量原点，仍须保留每个扇区的原热权。|
|[MATCH](MATCH.md)、[PREDICT](PREDICT.md)、[RANK](RANK.md)|最大权匹配、任意固定秩的短迹预测、低能维数检验。若共同谱底小于 \(g\)，(T98) 给预测误差 \(c e^{-gt}\) 的必要下端。实际误差上端仍待证明。|
|[MSEAM](MSEAM.md)、[MOMENTUM](MOMENTUM.md)、[RESIDUES](RESIDUES.md)|真实磁缝斜切、动量差和稀疏平移余类。单个全圆动量不能代替跃迁动量差。|
|[AUDIT](AUDIT.md)、[SHEAR-AUDIT](SHEAR-AUDIT.md)、[TENSION-AUDIT](TENSION-AUDIT.md)|第 87 轮四篇、整周提升及 (57)、(62)、(66)、(69)、(70) 的独立核查。旧起点图的反射会把距离 10 变成 11，可改面心邻接。空间平移补偿若多加平链 \(z\)，整周可多出 \(n_x[z]\)。|

## 复算

从项目根运行，Python 3 标准库即可，脚本不写文件。

```sh
python3 -B math_tools/handoffs/2026-12-13/physical-twist88/check.py
```

另加 `--october` 和本地十月原件树的根路径可验 [30 份原件](sources.sha256)。[TESTED.txt](TESTED.txt) 保存实跑命令与输出。[SOURCES.md](SOURCES.md) 给原件行号及外部文献的使用范围。[card.json](card.json) 给卡片资料。整数组、分数及有限矩阵复算覆盖反例、缝补偿、双 Fourier 取向、热迹递推和选择矩阵等式。它们没有检查极限存在性或实际 Wilson 短迹条件。
