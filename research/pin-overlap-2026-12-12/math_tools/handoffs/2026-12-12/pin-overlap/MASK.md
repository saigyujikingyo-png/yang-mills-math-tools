# 把非平坦交叉从真实费用里消去

采用 [IDENTITY](IDENTITY.md) 的真实预测与符号。所有平方由同一格、同一张热圆和同一列源计算。把 \(b_{j,e}\in[0,1]\) 乘在第 \(j\) 条缝的第 \(e\) 个环境分量上，允许依赖完整场。在一条空间边的整个颜色向量上使用相同标量。写

\[
 \begin{split}
 N_b(V)&=\sum_{j,e}E\, b_{j,e}(|V_{j-1,e}|^2+|V_{j,e}|^2),\\
 W_b &=\sum_{j,e}E\, b_{j,e}|w_{j,e}|^2,\qquad
 \chi_{j,e}=E[2-b_{j,e}-b_{j+1,e}\mid X_j],\\
 T_j &=J_j^*J_j+\chi_j,\qquad v_j=T_j^{-1}D_j f_j,\qquad
 R_\chi=\sum_j\langle D_j f_j,v_j\rangle .
 \end{split}
\]
同一内层的空间边在两张缝中按时间标签对应。以 \(g=1-b\) 记互补掩码，\(N_g+N_b=2N\)。事件在积分分部之后才进入费用。若直接在联合散度内将试场乘上读了外部的掩码，式 (1) 将失去依据。

## 1　有限格上的可计算式

把 [IDENTITY (4)](IDENTITY.md) 的 \(c=1\) 和 (5) 各取一半，在坏集只保留
\[
 2\|w-V_{j-1}-V_j\|^2+2\|V_{j-1}-V_j\|^2
 =2\|w\|^2+4(\|V_{j-1}\|^2+\|V_j\|^2)
       -4\operatorname{Re}\langle w,V_{j-1}+V_j\rangle
\]
的带权积分。在好集舍掉两个非负平方。令 \(p_j\) 为
\[
 D_j f_j-\tfrac12\Pi_{X_j}E[b_j w_j+b_{j+1}w_{j+1}\mid X_j].
\]
相加以前将两项搬到 \(X_j\) 真实框架。\(\Pi_{X_j}\) 是逐边切投影。观察
\(\sum E\langle V_j,\chi_j V_j\rangle=N_g(V)\)，对任意试场得到

\[
 \mathcal D\ \ge\
 8\sum_j\operatorname{Re}\langle p_j,V_j\rangle
 -4\sum_j\langle V_j,T_j V_j\rangle+2\mathcal H+2W_b .
\]
按 [PRESSURE (7)](PRESSURE.md)，\(T_j\) 可逆，故
\[
     \boxed{\mathcal D\ge4\sum_j\langle p_j,T_j^{-1}p_j\rangle
                                +2\mathcal H+2 W_b.}                \tag{15}
\]
任意掩码在有限格上都成立。给定任一有限场字典，用完整 Gram 的 Moore–Penrose 逆即可替换上式中的预解项为其下界，交叉列必须保持。若只读一组 Hermite 系数，可保留下界而不需要上截其余正项。

## 2　保留全部高阶及同源梯度

在每根边的固定有限盒内，令 \(b\) 只支撑在有面弦长至少 \(\lambda>0\) 的配置。取 \(v\) 后不舍去任何余项，直接在 (4) 配方，得以下有限格恒等式
\[
 \begin{split}
 \mathcal D={}&4R_\chi+4\mathcal H+4W_b
     +4\sum_j E\|\sqrt{1-b_j}(w_j-v_{j-1}-v_j)\|^2\\
     &+\|\sum_j r_j+2J_\Sigma(v)\|^2+\mathcal E,\\
 \mathcal E={}&8\sum_{j,e}E\, b_{j,e}\operatorname{Re}
 \left(\langle v_{j-1,e},v_{j,e}\rangle-
               \langle w_{j,e},v_{j-1,e}+v_{j,e}\rangle\right).
 \end{split}                                                       \tag{16}
\]
确实 \(E(v)=\mathcal D-4R_\chi+4N_b(v)\)。展开坏集的平方后，\(4N_b\) 逐项消去。另一套由 (5) 给
\[
 \mathcal D=4R_\chi+4\sum_j E\|\sqrt{1-b_j}(v_{j-1}-v_j)\|^2
 +\|L-2J_{\rm alt}(v)\|^2
 -8\sum_{j,e}E\,b_{j,e}\operatorname{Re}\langle v_{j-1,e},v_{j,e}\rangle .\tag{17}
\]
(16)、(17) 各自用完整的 \(\mathcal D\)。

[GLUE (14)](GLUE.md) 同时控制两个有符号余项。固定几何后，存在格距无关的 \(C,c>0\)，使
\[
 \boxed{\quad\mathcal D+C M^2 e^{-c\beta}\ge
                   4R_\chi+4\mathcal H+4W_b .\quad}                 \tag{18}
\]
\(\chi\) 在坏集并不需要正的逐点常数。最小联合散度只依赖闭形式，没有额外热流截断。对应 \(b=0\) 取回 \(B^\circ\) 的等式，且该情形无需指数误差。对固定源表在右侧各项极化，对任意系数 \(u\)，上确界使用 \(\|\sum_i u_i U_i\|_\infty^2\le\|u\|_2^2\sum_i\|U_i\|_\infty^2\)。因此误差是原系数空间的绝对误差。转成归一误差需要付同表分母。

(16) 的高阶项和坏盒一阶项只计一次。若 \(v\) 仍取 \(B^\circ\) 的最优场，保留 \(4N_b(v)\) 在右端，得到
\[
 \mathcal D-4R^\circ+C M^2e^{-c\beta}
     \ge4\big(\mathcal H+W_b+N_b(v)\big).
\]
所以在四倍不等式接近饱和且绝对误差可忽略时，相邻场的差平方、坏盒一阶和场自身的坏盒质量都趋于零。它不要求每个加权驻点都已经分类，也不推出平坦背景的长波正隙。

## 3　同源可测的变分式

令 \(G_j=\bar J_j(\Gamma_j+\chi_j)^{-1}D_j\) 为标量正算子。由 [PRESSURE (9)](PRESSURE.md)
\[
 R_\chi=\sum_j\left\langle f_j,{G_j\over I+G_j}f_j\right\rangle
 =\sum_j\inf_u\left\{\|f_j-u\|^2+
      E\langle D_j u,(\Gamma_j+\chi_j)^{-1}D_j u\rangle\right\}.       \tag{19}
\]
上式的标量试函数给上界。若要给下界，选只读本片的切场 \(V_j\)，用
\[
  2\operatorname{Re}\sum_j\langle D_j f_j,V_j\rangle
          -\sum_j\|J_jV_j\|^2-N_g(V).
\]
(16) 与 (17) 是可选的两种余量，不相加。\(G_j\) 的阶数不限，绝非逐边独立替换。

当原源支撑与切口分离，\(\langle D_j f_j,V_j\rangle=E[\bar U_1\,J_jV_j(\omega_2)]\)，其中两份场只共享同一个 \(X_j\)，其余按条件律独立。实际只要共享片后，读 \(U\) 的内弧和用于联合散度力的另一份内弧条件独立即可。单份原场用 \(U\) 直接乘 \(J_jV_j\) 会由分部积分精确为零。成本 \(\|J_jV_j\|^2\) 在同一完整场上相乘，不能用两份条件独立力交乘去掉 \(\Gamma_j\)。\(N_g(V)\) 在真缝上直接乘权。有限步且未达平衡的两份采样不能无误差替换真正条件独立。此处没有使用任何旧统计链。
