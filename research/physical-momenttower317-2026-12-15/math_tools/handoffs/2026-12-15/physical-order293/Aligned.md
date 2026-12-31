# 不用第三条接路的长段版本

[Long L1](Long.md) 用一条已知原路在端点之间送回指定自旋。这里去掉那条路，以两条实际纵路各自的条件均值对齐端点。一个版本只作单位旋转，另一个版本可展开为真正的独立条件副本，不除任何随机数。对齐每步都做，投影却可隔许多步只做一次。在固定低自旋上，投影间距可以大到 \(c\beta h\log n\)。以下 \(h\) 是两路的格距。

## 1　两槽之间的对齐

完全沿用 [Long 第 1 节](Long.md) 的四维普通 Wilson 圆、整管记录 \(O\)、固定横距 \(h\)、\(s=H_h/\beta\)、\(n,m,J,\eta,N\)，两条原路 \(X_a,Y_a\)，以及 \(C_a,B_a,d,\ell,\gamma,L\)。以下只对同一个 \(h\) 在相同管中重复。令 \(j=2\ell-1\)，以实四元数记
\[
                \mu_x=E[X_a\mid O],\qquad \mu_y=E[Y_a\mid O].
\]
给两种版本。每个结果始终选定其中一版。

* 单位版。若两个均值均非零，令 \(u=\mu_x/|\mu_x|,\ v=\mu_y/|\mu_y|\)，取 \(P=u v^{-1},\ Q=v^{-1}u\)。有均值为零时 \(P=Q=1\)。
* 副本版。取 \(P=\mu_x\overline{\mu_y},\ Q=\overline{\mu_y}\mu_x\)，横线表四元数共轭。把 \(\pi_j\) 按对称幂多项式延拓到任意四元数，即 \(\pi_j(a)=|a|^j\pi_j(a/|a|)\) 于非零 \(a\)，零点置零。此时 \(\pi_j(P)\) 可以用 \(j\) 份相互独立的 \(X\) 和 \(j\) 份相互独立的 \(Y\)，各对作 \(X Y^{-1}\)，张积后压到对称幂。每份都按同一 \(O\) 的完整管内条件律重抽，且与 \(A_a\) 所用的样本独立。\(Q\) 只要把乘法次序对调。

对 \(A=C,B\) 定义**尚未选择总自旋**的局部算子
\[
          T_a(A)=\frac12\big[(I\otimes\pi_j(P)) A_a
                         + A_a (I\otimes\pi_j(Q))\big] .             \tag{D1}
\]
在单位版，第二路在起点或终点按各自的已知旋转校正，各占一半。校正使两路的单独均值方向在基本表示中对齐。副本版是同一算子乘以 \((|\mu_x||\mu_y|)^j\)，允许零均值。两版均为收缩。\(P\) 在步首共轭变换，\(Q\) 在步末共轭变换。反向时 \(P,Q\) 互换后取共轭，故 D1 反向恰为伴随。

连续 \(q\) 步仅在段端投影，取
\[
 \widehat M_b(A)=L^*\left(\prod_{a=bq}^{(b+1)q-1}{}^{\rm ord}T_a(A)\right)L,\qquad
 \widehat P_k(A)=\widehat M_0(A)\cdots\widehat M_{k-1}(A) .
\]
按 Long L2 定义
\[
 \widehat Q_k(A)=\frac{E\|\widehat P_k(A)\|_{\rm HS}^2}{2d+1},\qquad
            \widehat u_{\ell,d}(k)=\widehat Q_k(C)/\widehat Q_k(B).
\]
无第三条原路，未对整段逐场求逆。D1 仍需两路各自的真实条件分布。副本版的额外样本只用来实现对齐因子。

## 2　可用的间距与结论

取任意整数 \(2\le J_0\le J\)，\(1\le\ell\le J_0\)，并取
\[
     1\le q,\qquad 4J_0 q s\le(\log n)/16,\qquad
                          \eta'=n^{-5/8}.
\]
定义
\[
 \begin{aligned}
 \alpha_B&=\frac{3g_0+(4\ell^2-1)g_h}{2\beta}+\tau,\qquad
 \alpha_C=\alpha_B-\gamma s,\\
 \tau&=\begin{cases}
 0,&\text{单位版},\\
 3j(g_0+g_h)/(2\beta),&\text{副本版}.
 \end{cases}
 \end{aligned}
\]
对所有偶 \(k\) 且 \(kq<N\) 均有
\[
 \boxed{\quad
 \log\widehat Q_k(A)=-2kq\alpha_A+O(kq\eta' s),\qquad
 \log\widehat u_{\ell,d}(k)=2\gamma kq s+O(kq\eta' s).
 \quad}                                                            \tag{D2}
\]
对 \((k+2)q<N/2\) 的偶 \(k\)，每增加两段有
\[
 \boxed{\quad
 \log\frac{\widehat u_{\ell,d}(k+2)}{\widehat u_{\ell,d}(k)}
                   =4\gamma q s+O(q\eta' s).
 \quad}                                                            \tag{D3}
\]
因此在 \(\mathcal E_{J_0}\) 的正偶阶取 \(\widehat u_{\ell,\ell}\)，保持常数为一，得 \(\widehat K_k\)。这些实际比较算子的相邻比有保均匀正核的延拓，且
\[
 \begin{split}
 {\rm Var}_\nu(\widehat K_{k+2}f)&\le e^{-23qs}{\rm Var}_\nu(\widehat K_k f),\\
 {\rm Ent}_\nu(\widehat K_{k+2}p)&\le
             (1-c\min(qs,1))\,{\rm Ent}_\nu(\widehat K_k p).
 \end{split}                                                       \tag{D4}
\]
对所有窗口内函数 \(f\)、所有窗口内非负归一密度 \(p\) 一致。整体熵系数至多 \(C e^{-(12-C\eta')kqs}\)。与 Long 第 7 节的区别是每一纵步都用 D1 的校正，投影之间的间距伸长了。固定 \(J_0\) 时可选 \(q\asymp\beta h\log n\)，若只用两段并允许足够大的纵周期，已经有幂次降低。

## 3　误差如何穿过不投影的整段

在 [Long L6–8](Long.md) 的同一好记录上，取树规中的中心 \(m_x,m_y\)。单列基本表示的同一二次展开给
\[
  |\mu_x-e^{-3g_0/(2\beta)}m_x|
       +|\mu_y-e^{-3g_h/(2\beta)}m_y|\le C n^2\delta^3 .
\]
此处均值也先在树规中读，\(\delta=n^{1/16}\sqrt{n/\beta}\)。因而两均值均非零，取方向后误差至多 \(C n^2\delta^3\)。单位版中
\(P=m_xm_y^{-1}+O(n^2\delta^3),\ Q=m_y^{-1}m_x+O(n^2\delta^3)\)。
副本版中共同标量为 \(e^{-\tau}(1+O(J n^2\delta^3))\)。表示提升误差
\(C J n^2\delta^3\le C\eta s\)。

记 \(W_a=\pi_1(m_x)\otimes\pi_j(m_x)\)，两端恢复原标架后仍取同一中心旋转的两表示。令 \(B_{\rm cross}\) 为 [Fixed H4](Fixed.md) 的交叉项，\(E_B=I,\ E_C=\exp(sB_{\rm cross})\)。由 L7，
\[
             \| e^{\alpha_B} T_a(A)-E_A W_a\|\le C\eta s .           \tag{D5}
\]
确实在步末校正时，\(m_y(m_y^{-1}m_x)=m_x\)。在步首校正时，将其移过 \(E_A\) 只付
\(C J^2 \delta s\)，因为树规中 \(P\) 的单位方向离一至多 \(C\delta\)，而 \(\|E_C-I\|\le C Js\)。校正后同样对齐。原点规只多给两端共同旋转，保持 D5。特别所有 \(W_a\) 都与 \(B_{\rm cross}\) 对易，无需把不同步的 \(W_a\) 互换。

在全部纵步良好的一段内，比较 D5 的有序乘积。理想共同主项是
\(e^{q s B_{\rm cross}}\prod_a^{\rm ord} W_a\)。将 \(L\) 放到两端，只取 \(\gamma\) 的分量，其余每次错误可能暂时进入另一支。两支的差是 \(4\ell\)，因此
\[
 \left\| e^{q\alpha_A}\widehat M_b(A)
                    -L^*\left(\prod_a^{\rm ord} W_a\right)L\right\|
  \le e^{4J_0 q s}(e^{C q\eta s}-1)
  \le C q\eta' s .                                                   \tag{D6}
\]
最后一步用 \(e^{4J_0 qs}\le n^{1/16}\) 及 \(q s=O(\log n)\)。理想投影后是正交旋转。这里不能忽略两支间的差，尤其不能在 \(q s\) 任意大时用同一小误差。

## 4　整段异常时只扣除异常纵步的主因子

若某段有 \(j_b\ge1\) 根未通过 L6 的纵步，其余纵步仍可用 D5 的范数上端。每根未通过的纵步只用实际收缩性。故
\[
       e^{q\alpha_A}\|\widehat M_b(A)\|
       \le \exp(4J_0 qs+C q\eta s+C j_b J^2/\beta) .
\]
仅在这些段付 \(e^{4J_0 q s}\)，好段始终用 D6。对 \(k\) 段乘积平方，记 \(Z\) 为未通过的纵步总数，不利段数至多 \(Z\)。于是
\[
 \begin{split}
 e^{2kq\alpha_A}\widehat Q_k(A)
 &\le e^{C k q\eta' s}\,
                 E\!\left[(n^{1/8} e^{C J^2/\beta})^{Z}\right]\\
 &\le e^{C k q\eta' s}(1+C p_n n^{1/8})^{kq}
              \le e^{C' k q\eta' s}.
 \end{split}
\]
此处 L6 的 \(p_n\) 乘任意固定次幂仍小于 \(\eta' s\)。若将整个不利段从头到尾的主标量都除回，会额外付 \(e^{Cq J^2/\beta}\)，此费用未必能由该尾界支付。单段下端用 D6 及段良好概率至少 \(1-qp_n\)。反向时 D1 变成伴随，段核自伴，故 [Long L11–13](Long.md) 的闭迹与偶矩凸性直接给 D2–3。

最后对 D4 使用理想核 \(A_{4qs}\)。按 [Fixed H5](Fixed.md) 及 \(s'\to\infty\) 时 \(A_{s'}\) 一致趋一，有 \(A_{s'}\ge c\min(s',1)\)。在正偶阶至 \(J_0\) 的总核改变量至多
\(C(J_0+1)^2\eta' qs=o(\min(qs,1))\)，因为 \(J^2\eta'\log n\to0\)。
其余如 Long L5。D4 是实际积分比组成的无向轴算子上的熵估计。没有把 \(\pi_j(P)\) 本身或任一反向乘子单独认作正密度核。

