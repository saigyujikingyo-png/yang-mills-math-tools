# 第 105 轮独立复核　小空间非零动量的阈值

2026 年 12 月 14 日。复核 [MOMENTUM (34)–(37)](../physical-segments105/MOMENTUM.md)。
下文均在 [BANDS](../physical-segments105/BANDS.md)、
[TRANSFER (18)](../physical-segments105/TRANSFER.md)、
[小盒稿 §§1.1、18](../physical-curvature104/README.md)
及 [R91 来源表](../../2026-12-13/physical-renorm91/SOURCES.md)
所列原群、真实表和纸面输入下陈述。先取各固定物理盒的原格极限，
再令 \(u\downarrow0\)。写 \(H=\log(1/u),\ \ell=\log H\)，
\(w_j=uE_j(u\mathbf a),\ m_j\in\mathbb Z^3\)，\(D=\dim G\)。
保留 Gauss 投影、各有限分支和全部重数。

**原稿的判断。** (34)–(37) 成立。[AUDIT](AUDIT.md) 补述非解析项的局部延拓、
多周期的共同界、历史换算的符号、CHIRP 的固定时长及整数恢复。
[HEALTH_PLUS](../physical-matrixaudit105/HEALTH_PLUS.md)、
[TWIST_PLUS](../physical-matrixaudit105/TWIST_PLUS.md) 的尾界和逐块消缝用于这份复核。
以下缩短时长的证明重新作图和高斯比较。它不在超出原适用范围的时长上引用 (E1)、(P1)。

**进一步的纸面结果。** 在任一形状正紧集上，本稿得到
\[
     \inf_{m_j\ne0} u E_j(u\mathbf a)
                  =\frac{2\pi}{\max_i a_i}+o(1) .
\]
对任意固定 \(R\)，\(w_j\le R\) 的所有状态同时满足
\(w_j\ge 2\pi |m_j/\mathbf a|-o(1)\)。
对每个固定 \(m\)，该标号内每个固定序号的 \(uE\) 都趋于 \(2\pi |m/\mathbf a|\)。
详见 [SHARP (S1)–(S3)](SHARP.md)。
对固定 \(u>0\) 未给逐态的无误差光锥不等式。该结论也不涉及无穷体积质量间隙。

## 1　固定正常数下界

任一形状正紧矩形 \(\mathcal A\Subset(0,\infty)^3\)，存在 \(c_{\mathcal A}>0\)
和 \(u_0>0\)，使
\[
      0<u<u_0,\quad \mathbf a\in\mathcal A,\quad m_j\ne0
          \quad\Longrightarrow\quad w_j\ge c_{\mathcal A}.          \tag{1}
\]
特别对任意固定 \(P>0\)，有 \(L_P<\infty\)，使
\[
      \sup_{\mathbf a\in\mathcal A}
          \sum_{m_j\ne0}e^{-L_P\ell w_j}=O_P(H^{-P}).               \tag{2}
\]
式 (1) 包括实形状，下文先在每个固定有理形状证明，保持能量下界与分母无关。
式 (2) 的 \(L_P\) 可以随 \(P\) 增长。

### 1.1　有理形状

取 [AUDIT §2](AUDIT.md) 的同一辅助历史和至多 \(J=\lfloor\ell^2\rfloor\) 个原周期。
在每份比较格上令 \(k=\lceil L\ell\rceil,\ T=n k\)，\(L\) 固定。
记 \(\mathcal Z_b\) 为 (18) 的辅助积分，\(b\) 为任意整中间格平移。
[中心图 (C2)](CENTER.md) 给一个与 \(b\) 无关的公共慢域，
在其上用 [快变量 (D1)](DECAY.md) 比较条件快积分。
公共底为正，故误差可相对于同域的普通积分估计。
由 [树规 (T1)、(T6)](TREE.md) 控制余域并除以普通总积分，
对任意固定正整数 \(r\) 得
\[
 \left|\mathcal Z_b/\mathcal Z_0-1\right|
 \le H^{D+o(1)}e^{-c d k}
   +H^{o(1)}\left[H^{-(r+1)/2}+e^{-c k/(r+1)^2}\right]
   +\epsilon_\infty .                                              \tag{3}
\]
这里 \(d,c>0\) 在 \(\mathcal A\) 上可统一取，
\(\epsilon_\infty=O_M(H^{-M})\) 对每个固定 \(M\) 成立。
选 \(r\) 使 \((r+1)/2>D/2+5\)，再取 \(L\) 使
\(cd L>3D/2+5,\ cL/(r+1)^2>D/2+5\)。
由 [TRANSFER (18)](../physical-segments105/TRANSFER.md)
\[
   K_N(k;b)-K_N(k;0)
     =\big(K_N(k;0)+O(\epsilon_\infty)\big)
                  \big(\mathcal Z_b/\mathcal Z_0-1\big)
                         +O(\epsilon_\infty).
\]
普通 \(K_N(k;0)\le K_N(1;0)\le H^{D/2+o(1)}\)，
故真实差至多 \(H^{-4}\)。这里只利用 (18) 中同一标量，不需要 (21) 的精度。

按 [AUDIT §§2–3](AUDIT.md) 先取物理极限，
再做 (37) 的有限平均和公倍数恢复，得非零标号的总质量
\(\le 3J H^{-4}+K_u(1,0)e^{-(k-1)\ell}\le H^{-2}\)。
逐个能级有 \(k w_j\ge2\ell\)，故可取 \(w_j\ge1/L\)。
这个 \(L\) 与形状的分母无关，但本小节的 \(u_0\) 可依赖有理形状。

### 1.2　实形状与同一有理平移角色

在 \(\mathcal A\) 外取稍大的正紧矩形，沿其中一根空间轴 \(x\) 改变倍率，
余两根为 \(y,z\)。在单位 \(u\) 中令
\[
 g(x)=u^4 xyz\{P(\infty,ux,uy,uz)-P(\infty,\infty,uy,uz)\},
 \qquad \lambda(x)=g(x)-w(x).
\]
[R91 (T2)](../../2026-12-13/physical-renorm91/THERMODYNAMICS.md)
对稍大矩形给 \(0\le g\le C\) 一致于小 \(u\)，
必要时先把单位 \(u\) 乘该矩形各边倍率的共同正下界以使 (T2) 的倍率至少一。
[ANGLE (2)、(6)](../../2026-12-12/physical-cooling85/ANGLE.md)
及 [LABELS (3)](../../2026-12-13/physical-shift87/LABELS.md)
对每条实解析谱支给 \(|\lambda'|\le C(1+w)\)。
这里 \(r_0\) 取在稍大轴区间左边。由 \(g\) 凸且有界，\(|g'|\le C\) 几乎处处。
因而沿三根轴逐段接续任一有限能支，
\[
   |\log(1+w')-\log(1+w)|\le C\|\mathbf a'-\mathbf a\|_1 .          \tag{4}
\]
实谱支存在且在有限窗内可延拓的依据为 LABELS §§1–2。
在交叉处按相遇的支直和处理。

若只需 (1)，任选一根轴上一个使该能级角色非平凡的有限阶平移。
沿该轴用 [LABELS](../../2026-12-13/physical-shift87/LABELS.md)，
沿其余轴用 [LABEL](../../2026-12-13/physical-shear86/LABEL.md)。
这些引理保证可沿带该角色的支接续。下面记录更一般的版本，供逐向量使用。
固定任意有限分母 \(q\) 和三轴平移群 \((\mathbb Z/q)^3\)。
对任一群元的迹，若变动的 \(x\) 上比例为最简 \(p/d\)，
[小盒稿 §18.1](../physical-curvature104/README.md) 的两次去缝给
\[
 |Z_\sigma(t,x;y,z)|\le Z(dt,\Re x/d;y,z)
\]
用于沿 \(x\) 的全纯延拓。先以 \(x/d\) 做复时间并去酉缝，
余空间中的 \(dt\) 周期带旁观轴平移，再以 \(dt\) 做时间去掉该缝。
若 \(p=0\) 取 \(d=1\)。体积减法相同。取 \(t=j\eta\) 后右端
在复紧集是 \(C_q^{j+1}\) 以内，由普通谱按 \(dt\) 延长时间。
故 [LABELS (2)](../../2026-12-13/physical-shift87/LABELS.md) 的系数正规收敛
与 [LABEL (14)](../../2026-12-13/physical-shear86/LABEL.md)
的围道论证适用于每个群元。实解析分支上整套有限群的角色重数局部恒定，
交叉处取直和。这里 \(C_q\) 只用于定性标记，(4) 与 \(q\) 无关。
按有限网格选邻近的有理形状时，可以在指定能级后再选 \(q\)。

在稍大矩形内取有理有限网，使 (4) 可将 \(w<1/(2L)\) 送到网点的
\(w'<1/L\)。一旦起点 \(m\ne0\)，选 \(q\) 使 \(m\bmod q\ne0\)，
终点仍有非平凡角色，与 §1.1 在有限网的共同下界矛盾。得 (1)。
再用 (T1) 的普通迹上端，任意实 \(s\ge1\) 均有
\[
       \sum_{m_j\ne0} e^{-s w_j}
            \le H^{D/2+o(1)}e^{-c_{\mathcal A}(s-1)}.
\]
这同时给 (2) 和原稿 (34) 对任意固定 \(C>1\) 的版本。

## 2　怎样复核更强的阈值

上一节到此独立闭合。若只要固定正常数，不需下列加强。
更强结论可从 [CENTER](CENTER.md) 的换元、[DECAY §§1–3](DECAY.md)
的零背景与加权估计直接进入下列三步。[WINDING §2](WINDING.md)
用普通圆的小球下界即可，因而本路线不依赖 [TREE (T1)](TREE.md) 的树行列式
或 (F4) 的真空差。

1. [ATLAS](ATLAS.md) 用任意空间平坦三元组的共同中心化子分离慢变量。
   图的权重读取真实第零片并对起点求平均。
   在每个非零空间频率 \(p\)，无穷时间线的逆阵按
   \(\exp[-(1-\delta)\min(|p|,K/n)|j-l|]\) 衰减。
   证明用一阶交叉项实部抵消，保留低频导数项的准确系数一。
2. [WINDING](WINDING.md) 只对跨过长空弧的低模协方差和行列式作复延拓。
   每条弧内增加一个空间周期时，用 \(k_{\rm col}\mapsto k_{\rm col} f_i^{-1}\)
   抵消颜色扭角。对每一条弧提取同一个离散角色，衰减指数按弧长相加。
   (W3)、(W6)、(W10) 的方向和自变量尤其重要。
3. [SHARP](SHARP.md) 以 \(q_0,2q_0,\ldots\) 的共同因子先对齐余类的小代表，
   再用公倍数与 (A3) 回到整数。在固定动量处，反向上界只用固定时间和固定分母的首项。
   有理有限网到实形状依赖上面的 (4) 与有限平移群的角色延拓。

**否证条件。** 若存在 \(u\downarrow0\)、某正紧形状列、固定 \(R,\xi>0\)
及真实态满足 \(w_j\le R\) 且 \(a_{\mathbf a}(m_j)-w_j\ge\xi\)，
则 (S1) 失败。优先复查 (W10) 的独立周期性及 (A5) 的低空间频率系数。
若只发现某一有限盒上的负偏差趋于零，则与 (S1) 相容。

**参数次序。** 先固定要检验的能窗 \(R\) 与允许偏差 \(\xi\)，
按 [SHARP §1](SHARP.md) 选 \(\delta,L\) 和所需负幂 \(P\)。
再按 [WINDING §§1–2](WINDING.md) 选展开次数 \(r\)、频率截断 \(K\)。
每个平坦三元组先按 [ATLAS §3](ATLAS.md) 选 \(\eta_f\)，之后取有限子覆盖。
上游的时间读径指数在 \(A\) 之前确定。定 \(A\) 后取 \(P_{\rm face}\)，
再取慢、快域的幂，最后定 \(P_0\) 及 (13) 的参数。所有这些常数均先于
\(H\to\infty\) 固定。对每个 \(H\) 才选多个原周期并各自取原格极限。

## 3　离线复算

从项目根运行

    python3 -B math_tools/handoffs/2026-12-14/physical-momaudit105/check.py

脚本使用 Python 3 标准库，不联网、不写文件。输入和反向例都在 [check.py](check.py) 内。
精确整数及有理数测试覆盖分母、三角窗、空弧及多重 Fourier 平均。
小型数值试验交叉检查倾斜周期、无穷线绕行和、行列式、颜色 Haar 对消、
可测插入与低频时间衰减。有限试验不验证原群推前、无穷尺度尾部或极限换算。
还以时间依赖且不与时间扭角对易的二阶矩阵势检查 (W3)。
[复算记录](CHECKS.txt) 中，\(O^\rho\) 右乘无穷线逆核的最大误差
为 \(1.11\times10^{-16}\)，改成左乘出现约 \(0.00276\) 的偏差。
另一项反向试验固定颜色缝后，所得函数不再具有完整的单弧周期。
本稿没有重新编译早期 Lean 项目。
[输入指纹](INPUTS.sha256) 记录本目录直接链接的 33 份上游文本。
在同一版项目根可用以下命令比对

    sha256sum --check math_tools/handoffs/2026-12-14/physical-momaudit105/INPUTS.sha256
