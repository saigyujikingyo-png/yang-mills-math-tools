# 低频的均方消失

沿用 [GREEN](GREEN.md) 的 \(D,B,\zeta_t,m\) 及 [BLOCK](BLOCK.md) 的 \(N\)。
证明
\[
 \|B\|_2=o(\epsilon),\qquad
      \|D-J(\zeta_t)\|_2=o(\epsilon).                              \tag{18}
\]

## 1　先给低频一个慢变性

由 \(u\in[0,1]\) 时 \(t(1-u)u^{2t}\le(1-u^t)u^t\)，结合 (6)，
\[
 t\|d_DB\|_2^2\le 12\langle D,(I-K_D^t)B\rangle=o(m^2).
\]
此处内积已取空间和概率平均。令 \(W=BQ\)。逐场 \(B\) 一致有界，
\(d_{XY}Q\) 由电面弦距控制。与 (3) 一样截到 \(\epsilon\log\beta\)，得
\[
 \sqrt t\|d_{XY}W\|_2=o(m),\qquad
              \|(I-K_{XY}^t) W\|_2=o(m).                          \tag{19}
\]
第二式用 \((1-u^t)^2\le t(1-u)\)。

## 2　高频与磁面测试的配对

由 (3)、\(A=DQ\)、[SCORE (13)](SCORE.md)，只须控制
\(K_{XY}^t[J(\zeta_t)QN]\)。先用 (5) 换成固定 \(j\)，
\(L^2\) 代价除以 \(\epsilon\) 的上极限至多 \(C(1+j)^{-1/4}\)。
令 \(\chi_j(q)=\epsilon^{-1}G_{X,j}d_X^*a\)。则
\[
 \epsilon^{-1}J(\zeta_j)QN
    =J(\chi_j(q'))Q'N-J(\chi_j(q))QN+J(\chi_j(q'))(Q-Q')N .
\]
前两项各是单份真圆上固定模板的等变表。
送到同根的极限为高斯面表的线性式乘偶函数，
故热平均按 [SCORE (14)](SCORE.md) 趋零。
最后一项的 \(L^2\) 范数趋零。确实 \(\chi_j\) 对固定 \(j\) 有统一四矩，
而 \(A=Q'-Q\) 有界且趋零于概率。后者可直接由 [BLOCK §3](BLOCK.md)
得出，那里固定任意小的 \(\eta\)，再让 \(\beta\) 趋无穷。
所用单块只要求边长 \(O(\beta^{1/8})\)，无需长宽比假设。
令 \(j\to\infty\) 遂得
\[
                       \|K_{XY}^t(WN)\|_2=o(m).                   \tag{20}
\]
也可免用单块粗估计。上述最后一项在乘回 \(\epsilon\) 后，
截到 \(|\chi_j|\le\epsilon^{-1/2}\) 给 \(O(\sqrt\epsilon\,m)\)，
尾部用 \(|A|\le C\) 及统一四矩给 \(o(\epsilon)\)。

## 3　从一个方向到三个方向

把 (20) 与 \(W\) 配对，由热核自伴、(19) 及 \(\|W\|_2\le m\) 得
\[
 E\,|\Lambda|^{-1}\sum_z \operatorname{tr}(W_z^*W_z N_z)
                         =o(m^2).                                  \tag{21}
\]
这一步保留了非负二次型。对 (10) 的另外两张面，将 \(W\) 沿长度至多 4
的路径作 \(XY\) 运输。由 (19) 替换为根处的 \(W\)，均方根误差 \(o(m)\)，
因 \(N\) 范数不超过一，二次型误差 \(o(m^2)\)。
三式相加得
\[
                      E\,|B_z|^2 1_{\{z\ {\rm 合格}\}}=o(m^2) .   \tag{22}
\]
平移不变使每个顶点都可取同一上端。

最后对每个起点 \(x\)，在半边长 \(\lfloor\sqrt t\rfloor\) 的立方内置入
\(\ge c t^{3/2}\) 个间距至少 8 的格点。按 [BLOCK §2](BLOCK.md)
及自由核下界，除概率 \(Ce^{-ct^{3/2}}\) 外，
\(\sum_z p_t(x,z)1_{\{z\ {\rm 合格}\}}\ge c'>0\)。
用 \(B\) 有界及 \(m\ge\epsilon\)，例外部分为 \(o(m^2)\)。
另一方面，均匀起点的惰性路径满足
\[
 E\,\mathbb E_{\gamma}\big|B_{\gamma_0}
                  -T^D_\gamma B_{\gamma_t}\big|^2
         =2\langle B,(I-K_D^t) B\rangle=o(m^2)
\]
由 (6) 得出。只取合格终点，配合 (22) 及三角不等式，
有 \(c'\|B\|_2^2=o(m^2)\)。注意从未把合格事件和 \(B\) 假定为独立。
由 (3)、(5)，\(\|D\|_2\le O(\epsilon)+o(m)\)，
故 \(m=O(\epsilon)\) 并得 (18)。

## 4　实部和虚部

由 (2)、(7)、(18) 及 Cauchy，平移一致地
\[
 E\left|\epsilon^{-2}E_*(|v_x|^2)-6g_3\right|=o(1),\quad
 E|v_x|^4=o(\epsilon^2),\qquad
                    \|s v-\zeta_t\|_2=o(\epsilon).                 \tag{23}
\]
四次矩用 \(J\) 反对称，故 (18) 的对称部分直接控制。
[符号](SIGN.md) 给额外长宽比条件下
\(\sup_{x,y}\Pr(s_x s_y<0)=o(\epsilon^2)\)。
又 \(0\le 1-\sqrt{1-u}-u/2\le u^2/2\) 于 \(0\le u\le1\)，
于是
\[
 \left|1-s_xs_y-\tfrac12(|v_x|^2+|v_y|^2)\right|
 \le 2\,1_{\{s_xs_y<0\}}+C(|v_x|^4+|v_y|^4).
\]
先取 \(E_*\)，再取外层绝对一矩即得 [README (1)](README.md)。
