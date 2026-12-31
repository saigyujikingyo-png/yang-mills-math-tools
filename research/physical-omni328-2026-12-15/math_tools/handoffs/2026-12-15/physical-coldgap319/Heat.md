# 原下穿峰的两个短热时与三维全零深带

2026-12-30，独立条件推导。沿 [Angle](../physical-plateau313/Angle.md) 的同史及限序。保留普通正热谱、整数重数、真三维平移、实际商格和同一四体积减法。只在已取出的实表上变动热时间。固定充分大的 \(m\)，再沿 [Heat (13)](../physical-peakturn302/Heat.md) 的下穿峰取晚层。一般仅满足 A277.9 的格点未给 (13)。令
\[
  Z(T,x)=\sum_i e^{x\mu_i(T)}
        =\sum_j e^{T\lambda_j(x)},\qquad
  A_n(x)=\lambda_1(x),\quad a=A_n(1)\to a_*=1/m .
\]
在 \(x=1\) 的概率记为 \(p\)，\(P_i\in\mathbb Z^3\) 是空间 \((T,1,1)\) 的三个真整数，\(V_i=-\mu_i(T)/T\)。下文的能带用共同减法后的 \(\mu\)，未作归首平移。置 \(t=\log T,\ \alpha=5/2\)。

另有独立的 [同余均分 M1–8](Residue.md)。删去指数窄核心后，\(-D_1 T\le\mu\le(a_*-\epsilon)T\) 内的任意开闭能窗，沿任意 \(2\le n\le T\) 的每个纵整数余类原权等于窗内总原权的 \(1/n\) 加 \(O_m((n\sqrt T)^{-1})\)。任一真纵整数与单位深箱的交集原权至多 \(O_m(T^{-3/2})\)。这两条不依赖 Q3。

## 1　一个不使用 R1 的检验

取常数 \(d=a_*/12,\ b=a_*/4,\ C=24/a_*\)，并写
\[
  r=Ct,\quad R=Ct^2,\quad
  F(u)=\log\frac{Z(T,1-u/T)}{Z(T,1)}
           =\log E_p e^{uV},\qquad
  \mathcal E_T=\frac{rF(R)-R F(r)}{R-r}\ge0 .                    \tag{Q1}
\]
存在固定 \(D>d,\ c>0\)，原下穿峰满足
\[
 \boxed{\quad
 p\{P=0,\ d\le V\le D\}
       \ \ge\ cT^{-\alpha}\exp(-\mathcal E_T).
 \quad}                                                        \tag{Q2}
\]
\(\mathcal E_T\) 只用同一截面的三只普通实迹。也可将 \(F(u)\) 换成 \(T[A_n(1-u/T)-a]\)，代价为 \(O_m(1)\)。因此 \(\mathcal E_T=O_m(1)\) 便得 [Bulk B2](../physical-plateau313/Bulk.md) 的原幂次、三维真全零、深带计重和单位窗下端。该检验只问 \(x\le1\)，不要求 \(q_0/a<1/2\)，也不要求每一条触顶根在右侧斜率均为负。B2 在这里可与浅带另有大量全零根并存。

**直接的谱条件。** 设固定 \(M\ge0,\ \eta>0\)，对所有充分晚峰的每个长时根有
\[
  g_j:=T(a-\lambda_j(1))\ \in\
                  [0,M]\ \cup\ [\eta(\log T)^3,\infty).
                                                                  \tag{Q3}
\]
则 \(\mathcal E_T=O_{m,M,\eta}(1)\)，从而 B2 成立。允许有多份差仅为 \(O(1/T)\) 的头根，彼此斜率可以很不同。条件只关心这批根与其余根之间的距离。若根组的一阶矩阵在两块间无耦合，可把三次降为二次并对二次项取充分大的常数，见第 3 节。

反过来，若对 Q2 中的同一 \(d,D\) 存在下穿峰列满足
\(T^{5/2}p\{P=0,\ d\le V\le D\}\to0\)，则必能在该列选出真实长时根使
\[
                g_{j(n)}\longrightarrow\infty,\qquad
                g_{j(n)}/(\log T)^3\longrightarrow0 .             \tag{Q4}
\]
取子列后可用同一有序编号。仅有 Q4 不推出 B2 失败。未证 Q4 在 Wilson 同史中不可能。

## 2　先放大负带，再用第二只热时撤回

[Heat (13)](../physical-peakturn302/Heat.md) 和其峰头熵式给
\[
 E_p V\ge a_*/6-o(1).
\]
为了用较大的 \(b\)，另用 [Exponential E1](../physical-plateau313/Exponential.md)。取
\(\lfloor h(1-e^{-\sigma T})\rfloor\) 份指数窄的三维全零核心，因
\(Z(T,1)=2h+O_m(T)\)，核心原权为 \(1/2+O(e^{-c_0 T})\)，其均值贡献指数小。补集的条件均值至少 \(a_*/3-o(1)\)，故由 Jensen
\[
                 E_p e^{uV}\ge \tfrac13 e^{bu},\qquad 0\le u<T .       \tag{Q5}
\]
不使用 E1 时可取 \(b=a_*/8,\ d=a_*/24,\ C=48/a_*\)。

在 \(x=1-r/T\) 上，紧段 Lipschitz 保住 \(A_n(x)>a_*/2\)，
[Angle N10](../physical-plateau313/Angle.md) 给全部真全零原权乘 \(e^{rV}\) 之和至少 \(c T^{-\alpha}e^{F(r)}\)。其中 \(V<d\) 的和至多 \(e^{rd}\)，按 Q5 除以 \(e^{F(r)}\) 后至多
\(3e^{-(b-d)r}=3T^{-4}\)。对于 \(V>D\) 则有
\[
 E_p[{\bf1}_{V>D}e^{rV}]
   \le e^{-(T/2-r)D}\frac{Z(T,1/2)}{Z(T,1)} .
\]
[Right R4](../physical-plateau313/Right.md) 及正紧段首指数上端给迹比至多 \(e^{C_m'T}\)，先取 \(D>4(C_m'+1)+d\)。因此对 \(\mathcal B=\{P=0,\ d\le V\le D\}\) 有
\[
  c_1T^{-\alpha}e^{F(r)}
     \le E_p[{\bf1}_{\mathcal B} e^{rV}]
     \le p(\mathcal B)^{1-r/R}e^{(r/R)F(R)} .                     \tag{Q6}
\]
右侧为 Hölder，用的是同一批根的同一标记。解出 \(p(\mathcal B)\) 即得 Q2，因为
\(T^{-\alpha R/(R-r)}=T^{-\alpha}e^{-\alpha t/(t-1)}\)。在 \(R\) 点不作任何筛能。Q1 中非负性由 \(F(0)=0\) 及凸性。

Q5 与原峰 \(Z(T,1)\asymp e^{Ta}\asymp h\) 意味着 \(r,R\) 两处 \(Z(T,1-u/T)\gg h\)。在该紧段 \(A_n\ge a_*/2\)，沿长时间用 [计重原稿 G5 证明的头根公式](Plate.md) 得
\[
  e^{T A_n(x)}\le Z(T,x)\le h+C_m e^{T A_n(x)} .
\]
所以在两点有 \(F(u)=T[A_n(1-u/T)-a]+O_m(1)\)，两个误差进入 Q1 的系数均有界。这也给 \(F(R)\le C_m'' R+O_m(1)\)，故无条件的 \(\mathcal E_T=O_m(\log T)\) 已够推出一个固定幂的下端。若 \(\mathcal E_T=O(1)\)，同一深带至少有 \(c h e^{dT}T^{-5/2}\) 份三维真全零，分到 \(O_m(T)\) 只宽一箱后有一箱原权至少 \(c'T^{-7/2}\)。

## 3　把弦线差写成有限维谱检验

沿任一候选反例列按 [Heat 第二节](../physical-peakturn302/Heat.md) 提取，取极限触顶的全部 \(k\) 份，头外有固定间隔。用该节实轴厄米矩阵 \(H_n\)，\(H_n(0)\) 已对角化。写
\[
   G=\operatorname{diag}(g_1,\ldots,g_k),\qquad
   J=-H_n'(0),\qquad
   f(u)=\lambda_{\max}(uJ-G),\qquad \|J\|\le L_m.
\]
这里 \(J\) 与 Heat 的 \(J_n\) 相反。由 \(O(|z|^4)\) 配对及有界二阶项，在 \(u=r,R\) 有
\[
             F(u)=f(u)+O_m(1+u^2/T)=f(u)+O_m(1).                 \tag{Q7}
\]
所有矩阵估计都在这个提取列内作。两点变形量趋零，头外的固定间隔由紧段有序根连续比较保持。也可以直接用 Heat 的全纯头根式及指数小余项。

给定 \(M\)，用 \(P_M\) 投影到 \(g_i\le M\) 的坐标，\(Q_M=I-P_M\)。记
\[
  s=\lambda_{\max}(P_M J P_M|_{\mathrm{Ran}P_M}),\quad
  h_1=\|Q_M J P_M\|,\quad
  g=\min_{i:g_i>M}g_i .
\]
若 \(Q_M=0\) 则 \(g=+\infty,\ h_1=0\)。当 \(g>2L_mR\)，有
\[
   f(r)\ge rs-M,\qquad
   f(R)\le Rs+\frac{R^2 h_1^2}{g-2L_mR}.
\]
第一式直接取压缩首向量。第二式对单位向量取 \(v=\|Q_M u\|\)，减 \(Rs\) 后二次型不超过
\(2Rh_1v-(g-2L_mR)v^2\)，再取最大值。故
\[
 \mathcal E_T
 \le O_m(1)+\frac{R}{R-r}
                 \left(M+\frac{rR\,h_1^2}{g-2L_mR}\right).         \tag{Q8}
\]
这在 Q3 下有界。更一般地，只要 \(g>2L_mR\) 且
\(rR\,h_1^2=O(g-2L_mR)\) 即可。若 \(h_1=0\)，可取
\(g\ge (2L_m+1)C(\log T)^2\)。如果在任一满足 Q3 的峰列上 Q1 无界，取趋无穷子列按本节提取，将与 Q8 冲突，故直接条件的常数也能统一。

若原幂次下端沿一列失效，则 Q2 迫使 \(\mathcal E_T\to\infty\)。对每个正整数 \(l\)，在充分晚层必有一份 \(l<g_i<(\log T)^3/l\)，否则会有 Q3 的无穷子列，取 \(M=l,\eta=1/l\)。缓慢增大 \(l\) 得 Q4。这样的根有 \(\lambda_i(1)>a_*/2\)，同史上端使可用的序号一致有限。

## 4　边界

(13) 约束平均斜率。若一份更快的负斜率支在原点所占热权很小，左移后它可超过原来占优的一支。只把左移热时的全零下端按一个固定能量上限撤回，会为这种竞争付出幂次。Q1 精确记录 Q6 方法的这笔费用。

例如考虑纯矩阵 \(G=\operatorname{diag}(0,t),\ J=\operatorname{diag}(v,v+\xi)\)，\(v,\xi>0\) 且 \(C\xi>1\)。则 \(f(r)=r(v+\xi)-t,\ f(R)=R(v+\xi)-t\)，弦线差恰为 \(t\)。若改为
\[
      G=\operatorname{diag}(0,g),\quad
      J=\begin{pmatrix}v&1\\1&v\end{pmatrix},\qquad
      g=t^{2+\delta},\quad 0<\delta<1 ,
\]
则 \(f(u)=vu+(\sqrt{g^2+4u^2}-g)/2\)。在 Q1 的两点 \(u/g\to0\)，弦线差为 \((1+o(1))rR/g\)，仍发散。这解释 Q8 保留非对角项的必要性。两只矩阵只核这条方法，均未实现双向普通正整数热谱、真缝、Wilson 同史和整个下穿前件，不能用来反驳 R1 或 B2。

本页未从原峰推出 R1，未排除 Q4，未证明所有下穿峰的 B2，也未反证 A277.4。若 \(m\) 最后继续增大，上文常数和起效阈值须逐个重取。

## 5　离线复算

项目根运行 `python3 -IB math_tools/handoffs/2026-12-15/physical-coldgap319/heatcheck.py`，只用 Python 标准库。12,810 组检查包括 432 组 Hölder 与凸性、1,504 组矩阵界和尺度、2,821 组商格换基及约分、1,600 条长方形缩边路径、5,950 组象限调和测度和 503 组有限群反演。有限代数优先用有理数，尺度例、复数调和测度和离散 Fourier 反演使用浮点数。它们未模拟原史，极限与解析估计仍由书面推导承担。
