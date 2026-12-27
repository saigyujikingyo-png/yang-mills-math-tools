# 裸位移、任意格距和精确尺度律

## 1　原对象和结论

固定十月紧矩阵群 \(G\) 及其原 Wilson 表示，满足 \(G.\mathrm{Simple}\)。只比较同一个群和表示。\(c=c_G>0\) 为 Gauge/Colors 的 slopeConstant。历史 \(A\) 具有原 Run、Campaign、Pillars、Funded，惩罚为固定正数。特别可取 Independent/ConstructionRun 的指定 fundedRun。比较时不同历史允许使用不同正惩罚与时钟。记
\[
 B^A_{N,p}=\beta^A(N,p,N),\qquad
 B^A_{N,\infty}=\lim_{p\to\infty} B^A_{N,p}.
\]
原索引 \(p\) 的物理整边为 \(R_p^A\)，细格距为 \(1/d_N^A\)。任选固定有限原索引 \(p_A\) 作坐标原点，记 \(B_N^A=B^A_{N,p_A}\)。在任意辅助物理形状 \(\ell=(t,L_1,L_2,L_3)\) 上放同一有限格 Wilson 参数 \(B_N^A+h\)，取 \(N\to\infty\)。记普通真空归一对数迹为 \(S_h^A(\ell)\)，每单位物理四体积减同裸参数全无限密度的相对压强为 \(P_h^A(\ell)\)。对迹取有限正边长，对压强允许无穷边。正谱含原完整 Gauss 和全部重数。

以 [第 89 轮 LIMIT (C14)–(C17)](../physical-real89/LIMIT.md) 及 [第 90 轮 OFFSET](../physical-infra90/OFFSET.md)、[THERMAL](../physical-infra90/THERMAL.md) 的纸面结论为输入。固定原索引的这些极限存在，关于实 \(h\) 和实形状联合连续，格距趋零时允许位移及形状同时趋于相应值。下文证明，对每个实数 \(h\)，
\[
 \boxed{\begin{aligned}
 S_h^A(\ell)&=S_0^A(e^{-h/c}\ell),\\
 P_h^A(\ell)&=e^{-4h/c}P_0^A(e^{-h/c}\ell).
 \end{aligned}}                                                    \tag{R1}
\]
同一恒等式对以 \(B^A_{N,\infty}\) 为零点的坐标以及**原 \(N,p\to\infty\) 联合极限** \(S_h,P_h\) 成立。特别，令 \(p_h(t)=P_h(t,\infty,\infty,\infty)\)，则
\[
                  t^4p_h(t)=(te^{-h/c})^4p_0(te^{-h/c}).           \tag{R2}
\]
对给定三维空间周期，有限能量按重数满足
\(E_{h,j}^A(\mathbf L)=e^{-h/c}E_{0,j}^A(e^{-h/c}\mathbf L)\)。
这由所有正时间迹确定有序热权得到。

跨两份历史时确实有相对常数。按固定锚点记号，存在唯一 \(\Gamma_{BA}\in\mathbb R\)，使对 \(F=S,P\) 都有
\[
 \begin{split}
 F_h^B(\ell)&=F_{h+\Gamma_{BA}}^A(\ell),\\
 B_M^B-B_N^A&= c\,\log(d_M^B/d_N^A)+\Gamma_{BA}+o(1)
              \qquad\bigl(M,N\to\infty,\ |\log(d_M^B/d_N^A)|\le K\bigr).
 \end{split}                                                       \tag{R3}
\]
任取固定 \(K<\infty\)。第二行只对这样的指标对断言。第一行在无此类指标对时同样有意义，且 \(\Gamma_{CA}=\Gamma_{CB}+\Gamma_{BA}\)。

还将给出一个在**任意**正实格距 \(a\downarrow0\) 上适用的裸参数函数，见 (R9)–(R11)。构造只调用同一表示的真实 Wilson 有限格热迹。

## 2　匹配两个已购入的格距

若 \(\log(d_M^B/d_N^A)\to s\in\mathbb R\)，则位移 \(\delta_{MN}=B_M^B-B_N^A\) 必收敛，极限只依赖 \(A,B,s\) 和锚点。按 RG/History 第 229–240 行 Selected.running，取 \(m=N\) 有
\[
               B_N^A=c\log d_N^A+o(\log d_N^A)
\]
及 \(B\) 的同式。因此 \(\delta_{MN}=o(b_N^A)=o(b_M^B)\)，其中 \(b_i^A=\bar\beta_A+c\log d_i^A\)。

若有子列 \(\delta_{MN}\to+\infty\)，在 \(A\) 的原 \(R=R_{p_A}^A\) 上以 \(h=\delta_{MN}\) 用 [SUFFIX (U1)](SUFFIX.md)。因 \(b_N^A/(1+h)\to\infty\)，一定有 \(N\ge j(h)\)。故 \(R/2\) 时间和 \(R^3\) 空间的对数迹发散。这个有限格的裸参数恰为 \(B_M^B\)，整格数完全相同。在 \(B\) 的物理坐标中其形状趋于 \(e^{-s}(R/2,R,R,R)\)，由固定原索引的正实热表收敛，对数迹有界，矛盾。负无穷情形对换两历史。因而位移有界。

对任意有限聚点 \(\delta\)，每个固定实 \(h\) 都可在同一整格数上用
\[
                 B_N^A+h+\delta_{MN}=B_M^B+h .
\]
对给定 \(\ell\) 选整格数使 \(A\) 的物理长度趋于 \(\ell\)。\(B\) 的长度自动趋于 \(e^{-s}\ell\)。同一格上的热迹完全相等。压强的每物理四体积换算是 \((d_N^A/d_M^B)^4\)，全无限体积减项也用同一个格点密度。令 \(F=S,P\) 时分别取 \(w=0,4\)，得
\[
          F^A_{h+\delta}(\ell)= e^{-ws} F^B_h(e^{-s}\ell).          \tag{R4}
\]
先取有限形状，再以压强在倒长度坐标的连续性包含无穷端。

若对同一 \(s\) 有两个 \(\delta\)，(R4) 使 \(S_h^A\) 关于 \(h\) 有非零周期。由 (U1) 先固定 \(h\) 取 \(N\to\infty\) 可得
\[
 \liminf_{h\to\infty}\frac{S_h^A(R/2,R,R,R)}{\log h}\ge D/4>0 ,
                                                                    \tag{R5}
\]
与周期矛盾。故位移极限唯一。特别在 \(s=0\) 相配时已得 (R3) 第一行。

若 \(A,B\) 的对数格距不能直接相配，按 [CLOCK (K1)](CLOCK.md) 同时输入 \(\log d_N^A,\log d_M^B\) 得一份共同辅助历史。对两份分别用 \(s=0\) 即得 (R3) 第一行。唯一性由 (R5) 保证，遍历三个历史即给可加性。以下只用这种零对数比的对接。

## 3　任意网格上的参考裸值

写 \(z=\log(1/a)\)。在网格距 \(e^{-z}\)、裸值 \(\beta\) 的真实有限格上记对应的量为 \(F(z,\beta\mid \ell)\)。\(\ell\) 的有限边需为格距的正整数倍。取紧的正四维矩形区间 \(K_0\)，使下列两点均在其内部，
\[
 (R/2,R,R,R),\qquad(R_*/2,R_*,R_*,R_*),
\]
其中第一点来自 \(A\)，第二点使用 (K1) **预先固定**的原周期。定义
\[
 f(h)=\max_{\ell\in K_0} S_h^A(\ell),\qquad
 f_z(\beta)=\max_{\ell\in K_0\ {\rm 对齐}} S(z,\beta\mid \ell).
\]
第二个最大值对大 \(z\) 是非空有限最大值，对 \(\beta>0\) 连续。\(f\) 连续且 \(f(h)\to\infty\) 当 \(h\to+\infty\)，由 (R5)。选 \(T>f(0)\) 使
\[
    b_*=\sup\{h:f(h)\le T\}=\sup\{h:f(h)<T\}<\infty .             \tag{R6}
\]
所排除的 \(T\) 至多可数。严格和非严格两个上确界若不等，则右侧最远的等号点是一个局部极小点，其值是某个有理端点闭区间上的最小值。此选择不要求热迹随裸参数单调。

固定 \(\nu=10^{-3}\)，考虑闭带
\(\mathcal I_z=[(1-\nu)cz,(1+\nu)cz]\)。在下列集合非空时定义
\[
  B(z)=\max\{\beta\in\mathcal I_z:f_z(\beta)\le T\}-b_* .          \tag{R7}
\]
将证所有充分大的 \(z\) 都有定义，且 \(B(z)/z\to c\)。最大值可有许多不相连候选，明确取最右一个。以下先用这个带内版本。[ESCAPE (U8)](ESCAPE.md) 证明对所有充分大 \(z\)，也可在全部 \(\beta>0\) 上取同一个最右合格值。

**逐子列检验。** 任给 \(z_j\to\infty\)，由 (K1) 沿子列有一份固定历史 \(B'\) 和层 \(M_j\) 使
\[
 z_j-\log d_{M_j}^{B'}\to0,\qquad R_0^{B'}=R_* .
\]
令 \(C_j=B_{M_j,0}^{B'}\)，\(\gamma=\Gamma_{B'A}\) 用此锚点。于是 \(C_j/z_j\to c\)，且对任意 \(\delta_j\to\delta\)，
\[
                     f_{z_j}(C_j+\delta_j)\longrightarrow f(\gamma+\delta).
\]
事实上同一格数在 \(B'\) 坐标下的各边只多一个趋于一的倍数。用固定 \(B'\) 的联合形状收敛，最大值上端由极大形状的紧性给出，下端可把任一极大形状向区间内对齐到格点得到。由 (R3) 第一行得到所写的 \(f\)。

特别 \(C_j-\gamma\) 最终在带内且合格，所以最大值存在。记其距 \(C_j\) 的差为 \(\delta_j\)，下界已固定。若有子列 \(\delta_j\to+\infty\)，由带的上限
\[
        \delta_j\le(\nu+o(1))c z_j,\qquad
           b_{M_j}^{B'}\ge200(1+\delta_j)
\]
最终成立。按 (U1)，在 \(B'\) 的原 \(R_*\) 上用裸值 \(C_j+\delta_j\)，相应半时长迹发散。以 \(e^{-z_j}\) 计该形状落在 \(K_0\) 内部，且整数格数不变，故与 (R7) 冲突。于是 \(\delta_j\) 有界。

任意有限聚点 \(\delta\) 都有 \(f(\gamma+\delta)\le T\)。对每个 \(h\) 满足 \(f(h)<T\)，\(C_j+h-\gamma\) 最终合格，故 \(\gamma+\delta\ge h\)。由 (R6)，\(\gamma+\delta=b_*\)。这证明沿所选子列
\[
               B(z_j)= C_j-\gamma+o(1).                           \tag{R8}
\]
只需对这一份 \(B'\) 调用其自身的上端、收敛性和 (U1)，无需不同辅助历史的误差一致。

由逐子列判据，若存在无穷远处未定义、或 \(B(z)/z\) 未趋于 \(c\) 的序列，以上子列便给矛盾。并且对任意 \(h_z\to h\) 和对齐形状 \(\ell_z\to\ell\)，
\[
                 F(z,B(z)+h_z\mid \ell_z)\longrightarrow F_h^A(\ell).
                                                                    \tag{R9}
\]
确实对任意序列按 (R8) 取子列，在 \(B'\) 坐标用位移 \(h-\gamma\) 的极限即可。压强单位之比趋于一，也可有无穷边。这个检验同样适用于任何给定的实际历史 \(B'\) 与可能不同的锚点，只须将排除正逃逸所用的形状换为该历史的原半时长形状。若它不在 \(K_0\) 中，可在 (R9) 证明后直接用下一节的双向比较。

## 4　由一阶已知斜率确定全部有界位移

设 \(z_j\to\infty,\ s_j\to s\) 为任意实数列。比较
\(\Delta_j=B(z_j+s_j)-B(z_j)=o(z_j)\)。
若沿子列 \(\Delta_j\to+\infty\)，先在 \(z_j\) 侧取 (R8) 的一份固定 \(B'\)。则 \(B(z_j+s_j)-C_j\to+\infty\) 且为 \(o(z_j)\)。在 \(B'\) 原 \(R_*\) 上按 (U1) 得半时长迹发散，在 \(z_j+s_j\) 坐标其几何形状趋于 \(e^{-s}(R_*/2,R_*^3)\)，与 (R9) 矛盾。负无穷时从 \(z_j+s_j\) 侧出发。故差有界。对每个有限聚点 \(\Delta\)，同一整格数比较如 (R4)，由 (R9) 得
\[
           F^A_{h+\Delta}(\ell)=e^{-w s}F_h^A(e^{-s}\ell).
\]
由 (R5) 排除周期，所以极限 \(\Delta(s)\) 唯一，仅依赖 \(s\)。

固定 \(s>0\)，令 \(z_j=js,\ s_j=s\)。已知 \(B(js)/(js)\to c\)，而相邻增量趋于 \(\Delta(s)\)。取增量的 Cesàro 平均给 \(\Delta(s)=c s\)。负 \(s\) 用倒序，零值直接。故 (R1) 成立，且
\[
     \sup_{|s|\le K}|B(z+s)-B(z)-c s|\longrightarrow0
                          \quad(z\to\infty,\ K<\infty).            \tag{R10}
\]
这里用任意 \(s_j\to s\) 的结论及紧性。这样数值斜率由原 Selected.running 确定，无须把逐步的 \(o(\log L_i)\) 当成末级 \(o(1)\)。

对任意固定历史 \(B'\)，令 \(z_j=\log d_{M_j}^{B'}\)，改取其任意固定锚点的 \(C_j\)。\(B(z_j)-C_j=o(z_j)\)。若差正逃逸，由 \(B'\) 原形状的 (U1) 与 (R9) 矛盾。若差负逃逸，在 \(z_j\) 侧另取 (R8) 的辅助历史，再以其 (U1) 与 \(B'\) 固定锚点的收敛性矛盾。任一有限差极限由 (R3) 第一行及 (R5) 确定，故 \(C_j=B(z_j)+\Gamma_{B'A}+o(1)\)。这给 (R3) 第二行。对 \(A\) 本身常数为零。

## 5　原联合极限和任意最终倍率

设
\[
 a_A=\lim_N(B^A_{N,\infty}-B^A_{N,p_A}).
\]
按 [THERMAL §1](../physical-infra90/THERMAL.md)，联合极限 \(F^{A,\infty}_h=F^A_{h+a_A}\)。因第 4 节的恒等式对任意基准 \(h\) 成立，(R1) 原样保留。不同历史都改成各自联合极限时，(R3) 的常数改为
\(\Gamma_{BA}+a_B-a_A\)。同一历史中固定原盒与联合极限的同名参数，仍须作这一步修正。

在 \(z\) 坐标取 \(B_\infty(z)=B(z)+a_A\)，则 (R9) 对应原指定联合极限。若需要光滑、严格单调的参考裸值，先在整数 \(z\) 之间线性插值，再与支集在 \([-1,1]\) 内的偶光滑概率密度卷积。由 (R10) 误差 \(o(1)\)，且所得 \(\widetilde B_\infty'(z)=c+o(1)>0\) 在充分大处成立。令 \(\sigma\) 为该尾部的反函数，取
\[
         a(\beta)=e^{-\sigma(\beta)},\qquad
         \frac{a(\beta+h)}{a(\beta)}
                            \longrightarrow e^{-h/c}
                        \quad(\beta\to\infty).                    \tag{R11}
\]
于是沿任意实裸参数 \(\beta\to+\infty\)，按此格距和任意对齐形状取极限，都由 (R9) 回到原指定热表。此函数由物理热表标定，不给出两圈系数或绝对长度单位的独立计算。

若只改末因子 \(d_N'=d_{N-1}l_N'\)，\(l'_N/L_{N-1}\to\alpha>0\)，在 \(1/d_N'\) 下仍取原联合极限的裸值 \(B^A_{N,p}+h\)，则实际位移为
\(h-c\log\alpha\)，其压强极限为 \(\alpha^4P_h(\alpha\ell)\)，迹为 \(S_h(\alpha\ell)\)。要保持原同名极限，在裸值上**加** \(c\log\alpha+o(1)\) 即可。此结论直接由同格数换算和 (R1) 得到，允许 \(N,p\to\infty\) 联合进行。未声称未经购买的末步也有完整有效作用历史。若另一份完整历史确实存在，则还应计 (R3) 的相对常数。

## 6　长时限度

由 (R2) 和 [第 85 轮 (P3)](../../2026-12-12/physical-thermal85/PRESSURE.md)，对一切 \(A\ge0,t>0\)，
\[
 p_{-A}(t)=e^{4A/c}p_0(t e^{A/c})\le e^{2A/c}p_0(t).
\]
故第 90 轮 [THERMAL (T1)](../physical-infra90/THERMAL.md) 的负方向上指数可由 \(4/c\) 降至 \(2/c\)。更一般地 \(h\mapsto e^{2h/c}p_h(t)\) 非减，按 \(t^2p_0(t)\) 非增直接换元即得。

\(\sup_{t\ge1}t^4p_0(t)<\infty\) 按 (R2) 与 \(\sup_{A\ge0}p_{-A}(1)<\infty\) 完全等价。这里的指数上端不足以给该有界性。正向裸位移和短圆的更强结论见 [UV](UV.md)。这些结论不证明长距离混合、支撑相唯一或正质量隙。

