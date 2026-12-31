# 只用一份场搬运补偿项

2026-12-17。DK1–14，有限格。用 [式 (29)](../physical-stride168/INPUT.md) 和 [SH1–20](../physical-shell169/DUAL.md) 的同一双副本，\(8\mid L,\ V=L^4\)，\(L\) 大于一个绝对常数，\(\beta\ge1\)。四维基本 \(SU(2)\)，正边概率 Haar，\(S=\sum_p(1-\operatorname{Re}P_p)\)，基本面各一次，实部取半迹。取速度 \(v_i U_e\) 的右不变正交架，\(i\) 含边及色方向。写
\[
 \rho\propto e^{-\beta S},\quad D_i=\beta^{-1/2}\partial_i,\quad
 g_i=D_i(\beta S),\quad \delta W=\sum_i(-D_i+g_i)W_i,\quad H_0=\delta D.
\]
一切范数含原律及全部自由指标，格点求和不除体积。有限实列可逐列合并。每根 \(e\) 上 \(Q_e\) 保留余边及六钉轴向坐标，\(P_e\) 是整根条件重抽。记
\[
 A_\angle=\sum_e(I-Q_e),\quad
 G=A_\angle\otimes I+I\otimes A_\angle+\sum_{e\in C}(I-P_{\diamond,e}),
 \qquad T=(K\otimes K)P_{\diamond,C}(K\otimes K).
 \tag{DK1}
\]
\(C\) 是任意预定的 [SC2 整色](../physical-scales159/README.md)。两份始终独立平衡启动，随后按这个 \(T\) 重复。\(J h=h(U)-h(U')\)，\(D_m(v)=\langle v,(I-T^m)v\rangle\)。\(h\) 可取任意 \(L^2\) 读数。

## 1　原 SH 估计的核对及新表

[SH5–6](../physical-shell169/DUAL.md) 给
\[
 D_m(v)\asymp\inf_w\{\|v-w\|^2+m\langle w,Gw\rangle\},
 \qquad 1-\Gamma_m\ge c D_m(J e_A).
 \tag{DK2}
\]
第一式的双向常数只需亏投影的有界重叠及正算子 \(B=K\otimes K\)。在 \(R=P_{\diamond,C}B\) 处有
\(\|v-Rv\|^2\le2(\|v\|^2-\|Bv\|^2)+2\|(1-P_{\diamond,C})Bv\|^2\)。
第二式用平稳首末报告对的带号楔积。换序时楔积差平方为四。同号对到同号对的楔积差为零，\(Je_A\) 也无差。不同号的初始概率不另作归一替换。

给一个一形式 \(W\)，按 SH1 定义
\[
 a_x=\sum_{x(i)=x} g_i W_i,\qquad t_x=\sum_{x(i)=x} D_i W_i,\qquad
 N_d(W)=\sum_{s=0}^d\|D^s W\|^2 .
\]
\(x(i)\) 为正边起点，\(D^s\) 为右架有序导数，\(a^\circ_x=a_x-Ea_x\)，\(t^\circ\) 同理。格 Laplace \(\Delta\) 的符号是 \(\omega_k=4\sum_\nu\sin^2(k_\nu/2)\)，Fourier 含 \(V^{-1/2}\)。新表为
\[
 {\cal L}_m(q)=\langle q,(\Delta+A_\angle+m^{-1})^{-1}q\rangle
 =\sum_k\langle\widehat q(k),(A_\angle+\omega_k+m^{-1})^{-1}\widehat q(k)\rangle .
 \tag{DK3}
\]
始终 \({\cal L}_m(q)\le{\cal C}_m(q)\)，右侧是原 SH2。这里 \(A_\angle\) 只作用单份场的标量函数，包含其固定空间。存在固定整数 \(d\) 和绝对常数 \(c>0\)，对任意整数 \(m\ge1\)，有
\[
 \boxed{\displaystyle
 D_m(Jh)\ \ge\
 \frac{c m|\langle h,\delta W\rangle|^2}
 {m\|\delta W\|^2+N_d(W)+{\cal L}_m(q)},\qquad
 q=a^\circ\ \text{或}\ t^\circ .}
 \tag{DK4}
\]
分母为零取零。这里不用 \(m\le V\)。下文的证明还允许在已中心化的 \(a\) 或 \(t\) 上扣除任意确定的对称矩阵乘储备读数表。第 4 节给一项更小的单份时间相关检验。[宏观时刻](SHELL.md) 再处理真正的固定空间。

## 2　同副本括号的播种和推进

用 \(X_{ij}=g_j D_i-g_iD_j\)。同边的 \(X_{ij}\) 杀死 \(Q_e\) 的像，跨份同色同名边者杀死 \(P_{\diamond,e}\) 的像。对条件域的光滑生成函数直接成立，对其 \(L^2\) 闭包按分布成立。SH7–8 的跨份延长中，若新边 \(k,l\) 与旧端 \(i\) 共面，而静止端 \(j\) 不在新边也与新边不共面，则同一公式在**一份内**仍成立
\[
 [X_{ij},X_{kl}]=(D_i g_l)X_{kj}-(D_i g_k)X_{lj}.
 \tag{DK5}
\]
确实 \(D_j g_l=D_j g_k=D_k g_j=D_l g_j=0\)。在 \(D_j\) 上的系数是 \(g_lD_k g_i-g_kD_l g_i\)，与右边一致。没有要求旧端 \(i,j\) 不共面。对混合块 \(B_{il}=D_i g_l\)，唯一共面双线性四元数配对给奇异值 \(1,1,|\operatorname{Re}P|\)。SH8 的 Gram 为
\(\operatorname{tr}(B^\top B)I-B^\top B\succeq I\)，故一旦已有两端九个 \(X\)，可以光滑一致地推进一端。SH9 的直接跨份证明也正确，但它给同份试验引入了另一份的导数。

**起始面。** 同份取共面异边 \(e,f\)，\(B=(D_i g_j)_{i\in e,j\in f}\)。令 \(A_b z=e_b\times z\) 是三只标准斜矩阵。对于同边角向运动 \(Y_e(B_1)=(B_1 g_e)\cdot D_e\)，其中 \(B_1\) 斜对称，直接取括号得
\[
 [Y_e(A_b),Y_f(A_c)]
   =\sum_{i\in e,j\in f}(-A_b B A_c)_{ij}\,X_{ij},
 \qquad |\det{\mathscr M}_B|=2|\det B|^3
                         =2|\operatorname{Re}P|^3 .
 \tag{DK6}
\]
\({\mathscr M}_B\) 的九列是这九个矩阵向量化。第一项来自 \(D_e\) 分量 \(-A_b B A_c g_f\) 和 \(D_f\) 分量 \(A_c B^\top A_b g_e\)。只交换异边导数。左右正交换基保持行列式绝对值，故可取 \(B=\operatorname{diag}(s_1,s_2,s_3)\)。六个非对角列的乘积绝对值为 \((s_1s_2s_3)^2\)，剩下三个对角列的行列式绝对值为 \(2|s_1s_2s_3|\)。单一零半迹面不能作统一起点。

**储备边与路径。** 取足够大但固定的整数 \(b\)。用 [SH10–13](../physical-shell169/DUAL.md) 的 \(I_x\)，含起点 \(4\lfloor x/4\rfloor+4z,\ z\in\{0,\ldots,b-1\}^4\) 的时间边全部三方向。置
\[
 u_x^2=\sum_{i\in I_x}g_i^2,\qquad
 r_i^x={\bf1}_{i\in I_x}g_i/u_x^2,\quad R_x=\sum_i r_i^x D_i,\qquad
 d_x=R_x^*1 .
 \tag{DK7}
\]
\(R_x(\beta S)=1\) 几乎处处，\(E d_x=0\)。把 \(d_x\) 当成 \(L^2(\rho)\) 中的列，设 \({\mathsf D}c=\sum_x c_xd_x\)。SH11 的私边沿一横轴移一格，每根只进入一根储备边，给私边外部后一维力投影密度有绝对上端，故 \(E u_x^{-p}\le C_{b,p}\) 于 \(p<b^4\)。由局部散度，超过固定距离有 \(\langle d_x,d_y\rangle=0\)。因此 \(\|{\mathsf D}\|\le C\)。

为表示 \(x,y\) 相邻时 \(i\in I_x,j\in I_y\) 的 \(X_{ij}\)，同根已是基本场。异根为不共面的时间边。距两组 \(O(b)\) 内另选 \(b^4\) 张互相隔开至少四格的 \(01\) 面作候选，每张的两根时间边为起始对。可在储备盒沿第二空间轴平移 \(12b+16\) 格后的四格网取，要求 \(L>100b+100\)。从任何一对起始边到目标，用 DK5 的推进次数为 \(O(b)\)。

具体地，先把第一根沿第二空间轴移一格，即可与第二根不共面。固定第二根，把第一根送至目标 \(i\)。再固定 \(i\)，把第二根送至目标 \(j\)。每段只需避开一根时间边及其共面邻边。将这一根平移到原点，禁去的时间边恰是时间零层、空间一范距至多一的边，禁去的空间边只在时间零和一层，且有空间端点为原点。允许的时间边在原时间层内可沿空间格步走到同一远处空间点，例如先把第一空间坐标送到大正值，若会穿过禁区则先把另一坐标沿远离零的方向移出三格，再送回。远处沿时间轴每步借一根空间边换回时间边。这给 \(O(b)\) 路径，周期足够大时全在局部提升内。每条路径只用确定的共面邻接。

**逆矩控制。** 写候选半迹为 \(c_\ell\)，\(s^2=\sum_\ell c_\ell^2\)。给定每张候选面所选一根边以外的一切，这些边条件独立。每个半迹是单位球线性坐标，倾斜球密度相对 Haar 至多 \(C(1+\beta)^{3/2}\)，由轴向球帽积分可见。另一方面，全体半迹绝对值小于 \(1/2\) 时各付至少 \(1/2\) 面价。[U72](../physical-uniform147/README.md) 或 SH34 给
\[
 \Pr(s<\epsilon)\le
 \min\{[C(1+\beta)^{3/2}\epsilon]^{b^4},
                  [C e^{-\beta/4}]^{b^4}\},\qquad 0<\epsilon<1/2.
 \tag{DK8}
\]
取两上端的几何平均，得 \(E s^{-p}\le C_{b,p}\) 于 \(p<b^4/2\)。

在 \(s>0\) 上，给各路径权
\(\theta_\ell=\zeta(c_\ell^2/s^2)/\sum_j\zeta(c_j^2/s^2)\)，其中光滑非负 \(\zeta\) 在 \([0,1/(2b^4)]\) 为零，在 \([1/b^4,1]\) 为一。每条活跃路径上 \(|c_\ell|\ge s/(\sqrt2 b^2)\)。先在 \(c_\ell\ne0\) 处用 DK6 的逆求出九个起始场，再用 DK5 **作为算子恒等式**逐次替换，最后按 \(\theta_\ell\) 合并候选。对一项 \(fX\) 用 \([fX,Y]=f[X,Y]-(Yf)X\)。

这样每个目标场为只含**同份单根角向场**的有限复合之和，系数在最左端，字长和展开中系数所受微分总阶至多 \(C(1+b)\)。初始逆每项只含一份行列式倒数，推进左逆的全部固定阶缩放导数有界。每次微分至多再加一份该倒数。因而把字的伴随再作用到系数，乘两份 \(r\) 后，所有项至多是常数、有限局部力的多项式及
\((1+s^{-1}+u_x^{-1}+u_y^{-1})^{C'(1+b)}\)
的积。这里 \(C,C'\) 独立于 \(b\)。每步只添一个基本场，微分沿其中一个方向，权 \(\theta_\ell\) 的 \(l\) 阶导数至多 \(C_{b,l}(1+s^{-l})\)。SH12
\(\|g_i H\|^2\le C(\|H\|^2+\|D_iH\|^2)\)
给任意固定阶局部力矩。先选 \(b^4>16C'(1+b)\)，再用 Hölder 和 DK8、SH11 得各项二范统一有界。可先在原场两端乘 \(s,u_x,u_y\) 离开零的光滑截断，截断的 \(l\) 阶导数只添同阶逆幂。按上述控制在二范取极限，避免在奇异集上直接作分部。

## 3　从角向亏损到空间差

新估计为
\[
 \boxed{\quad
 \sum_{x,\nu}|\langle d_x-d_{x+\hat\nu},v\rangle|^2
       \le C\langle v,A_\angle v\rangle .
 \quad} \tag{DK9}
\]
因为 \(R_x-R_y=\sum_{i,j}r_i^x r_j^y X_{ij}\)，上节的字展开中每项伴随作用于一后，属于末个角向场的亏投影像，二范均有界。每根只在固定邻域的固定多个字中出现。逐对 Cauchy 后求和即得。DK9 只用**第二份的运动**，故对双份的第一份参数完全不求导。它也证明 \(P_\angle d_x\) 与 \(x\) 无关，其中 \(P_\angle={\bf1}_{\{0\}}(A_\angle)\)。

复核 SH15–16 时，\(Y_x=\sum_{x(i)=x,j\in I_x}W_i(U)r_j^x(U')X^{12}_{ij}\)，于是
\[
 \sum_x Y_x^*1=(\delta W)(U)-\sum_x a_x(U)d_x(U').
 \tag{DK10}
\]
第二项前是负号。这里使用跨份 SH7–8，从最近的任一同名 \(C\) 边分别推进。原份上没有除力，局部力按 SH12 消去，只动到 \(W\) 的固定阶导数。第二份上按 SH11 支付 \(r\)。减去交换式后，确定的 \(Ea_x\) 乘 \(d_x(U')-d_x(U)\) 由 \(R_x^2-R_x^1\) 同样支付。各字按最后亏投影归并，得
\[
 |\langle w,J\delta W-{\cal R}(a^\circ)\rangle|
     \le C\sqrt{N_d(W)\langle w,Gw\rangle},\qquad
 {\cal R}(q)=\sum_x[q_x(U)d_x(U')-q_x(U')d_x(U)] .
 \tag{DK11}
\]
旧 SH17–18 若走跨份辅助路径，微分确须落到第一份的 \(F\) 上。其正阶导数求和可先按四维卷积行二范收，再用第一根导数邻近 \(x\)，不引入 \(V\)。DK9 使这一步对任意 \(L^2\) 第一份系数成立。任意确定的对称矩阵 \(B\) 给 \({\cal R}(B d)=0\)，故也可用 \(a^\circ-Bd\)。矩阵可逐列另取。

令 \(v=w-Jh\)，\(c_x(U)=E_{U'}d_x(U')v(U,U')\)。由 DK7、9 和 \(Ed_x=0\)，
\[
 \begin{split}
 \|c\|^2&\le C\|v\|^2,\\
 \langle c,(\Delta+A_\angle)c\rangle
   &\le C\langle w,(A_\angle\otimes I+I\otimes A_\angle)w\rangle .
 \end{split}\tag{DK12}
\]
第二行要注意 \(E'd_x(U')Jh=-\langle d_x,h\rangle\)。对只读空间边的 \(h\) 它为零，因为 DK7 的 \(R_x\) 只动时间边。对一般 \(h\)，在定义 \(c\) 后再逐点减去其在第一份的均值。此时 \(c\) 与从 \(w\) 构造再中心化的版本完全相同，两行仍成立，且与中心化 \(q\) 的配对不变。第一份角向操作可移到 \(w\)，空间差用第二份 DK9。

由于 \({\cal R}(q)\perp Jh\) 对任何中心化 \(q\) 成立，DK12 与平方根 Cauchy 给
\[
 |\langle w,{\cal R}(q)\rangle|\le C\sqrt{{\cal L}_m(q)}
          \big(\langle w,Gw\rangle+m^{-1}\|v\|^2\big)^{1/2}.
 \tag{DK13}
\]
再用 \(\langle Jh,J\delta W\rangle=2\langle h,\delta W\rangle\)，DK2、11 即给 DK4。将 \(a^\circ\) 换成 \(t^\circ\) 时，差 \(b_x=\sum_{x(i)=x}D_i^*W_i\) 零动量恰为 \(\delta W/\sqrt V\)。非零动量依 [OD7](../physical-order166/README.md) 逐相位有 \(\|\widehat b(k)\|^2\le C N_1(W)/V\)，且 \(V^{-1}\sum_{k\ne0}1/\omega_k\le C\)。故
\({\cal L}_m(b)\le C N_1(W)+(m/V)\|\delta W\|^2\)。
这也把原 SH3 交换对角迹的 \(m\le V\) 限制完全去掉。

## 4　用单份时间相关保留反对称抵消

DK4 里的 \({\cal L}_m(q)\) 还可换成
\[
 \begin{split}
 {\cal B}_m(q)
 &=\langle{\cal R}(q),(A_\angle\otimes I+I\otimes A_\angle+m^{-1})^{-1}
                                    {\cal R}(q)\rangle\\
 &=2\int_0^\infty e^{-s/m}\sum_{x,y}
 \left[
  \langle q_x,P_s q_y\rangle\langle d_x,P_s d_y\rangle
   -\langle q_x,P_s d_y\rangle\langle d_x,P_s q_y\rangle
 \right]ds
 \ \le C{\cal L}_m(q),\quad P_s=e^{-s A_\angle}.
 \end{split}\tag{DK14}
\]
内积相乘时按实列逐列相加。第二行只需单份原律的角向时间相关，保留交叉项的负号，\(P_s\) 是单位速率逐根角向钟。第一行以正算子对偶代替 DK13 即可，末个上端也是 DK12 对任意测试取对偶。DK14 在 \(q\) 加任意确定对称矩阵乘 \(d\) 时完全不变。用 \(t^\circ\) 时先用上一节的 \(b\) 界和平方根三角。所有角向钟只在估计中出现，目标仍是式 (29) 的原整色 \(T^m\)。
