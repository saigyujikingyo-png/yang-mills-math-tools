# 尺度平均中的谱流和正余量

本篇及 [VELOCITY](VELOCITY.md)、[FOUR](FOUR.md) 独立于同目录的局域场谱窗方法。
下面的压力包含三根有限周期。与 [WINDOWS](WINDOWS.md) 的单周期压力不同。

令 \(U=u_0e^x\)，沿同一张相容第二层实热表取
\[
 b(x)=U^4P(\infty,U,U,U),\quad
 I(X)=\int_0^X b(x)\,dx,\quad K(x)=\mathscr Z(U;U,U,U),\quad
 F(x)=\log K(x)+b(x).
\]
谱从真空起算，保留全部普通整数重数。物理假设和逐相回传见
[第 90 轮的输入说明](../physical-superlinear90/SOURCES.md)。
这里要证以下必要条件。
\[
 \boxed{\displaystyle
 b(x)\to0,\quad\log K(x)\to\infty
       \quad\Longrightarrow\quad
 \limsup_{X\to\infty}\frac{\log K(X)}{I(X)}
                                  <\frac1{0.750001}.}              \tag{39}
\]
若需要同表上一处的幂次判据，沿用 [RAISE](../physical-superlinear90/RAISE.md)。
(39) 本身只需完整实矩形上的正谱和横轴比较。它没有证明所需的低温压力上端。

## 34　把异常区间从积分里拿掉

记 \(M(x)\) 为 \(w_i=U E_i(U,U,U)\) 在概率 \(e^{-w_i}/K\) 下的均值。
[四向微分 (79)](../physical-seed89/CROSSING.md) 给出
\[
 F'=4b-4M,\qquad |b'|\le 4b+96b(x-\log2)\quad\text{几乎处处}.
\]
故 \(I(X)\to\infty\)，并且 \(\int_0^X M\le I(X)+O(1)\)。
假设 (39) 失败。以下选 \(Y_n<X_n\)，\(H_n=I(X_n)\)，
满足 \(Y_n\to\infty,\ H_n\to\infty,\ I(Y_n)=o(H_n)\)，
\[
 \sup_{x\ge Y_n}b(x)\le n^{-4},\qquad
 \lim_{n\to\infty} F(X_n)/H_n\ge 1/0.750001 .
\]
先固定每个 \(Y_n\)，再沿满足上述上极限的子列取 \(X_n\) 即可。

在 \([Y_n,X_n]\) 按长度 \(n\) 切分。去掉两端各三块及末尾不足一块的部分。
将 \(\int M>1/n\) 的块及其左右各两块也去掉。总共去掉 \(O(nH_n)+O(1)\) 块。
令 \(\chi_n\) 于余下每段的两端长 \(n\) 内由零按斜率 \(1/n\) 向内上升，
以一为限，长度不足 \(2n\) 时取两坡较小值，其他地方为零。
记 \([f]_n=H_n^{-1}\int\chi_n f\,dx\)。满足
\[
 [b]_n\to1,\quad [F']_n\to\lambda\ge1/0.750001,\quad
 [(\log K)']_n\to\lambda,                                        \tag{40}
\]
其中为收敛可再取子列。第一式由去掉及削薄的总长度 \(O(n^2 H_n)\) 和 \(b\le n^{-4}\)。
第二式的下端来自只损失 \((F')_+\le4b\)，上端至多四。
第三式对 \(b'\) 分部积分。这样避免用任何相对概率视为很小来删除热能的负项。

对每个固定 \(C>2\) 写
\(L_C(x)=\int_{x-C}^{x+C}(b+M)(y)\,dy\)。在 \(\chi_n>0\) 处，
\(L_C=o(1)\) 一致，且
\[
 [L_C]_n=O_C(1),\quad [L_C^2]_n=o(1),\quad
 H_n^{-1}\int |\chi_n'|L_C=o(1).
\]
在端部求积分时，\(\chi_n,\chi'_n\) 的支撑留有远大于 \(C\) 的余量。
对任一固定的 \(v\)，\(b(x+v)\) 视作 \(x\) 的函数，平均仍趋一。
这些估计可同时用于任意给定的紧 \(v\) 区间。

## 35　同一个分母和相容矩形

对 \(\ell=(t,L_1,L_2,L_3)=(t,\mathbf L)\) 为正，设 \(V=\prod L_j\)，
\[
 \mathcal F_x(\ell)=U^4tV P(U\ell),\quad
 h_x(\mathbf L)=U^4V P(\infty,U\mathbf L),\quad
 E_i=U E_i(U\mathbf L),\qquad
 Z_x(\ell)=\sum_i e^{-tE_i}.
\]
这里 \(E_i\) 左边用 \(U\) 作长度单位。于是
\(\mathcal F_x=t h_x+\log Z_x\)。在任一固定正紧形状盒内有
\[
 \begin{split}
  h_x+|\mathcal F_x(\ell)-F(x)|+|\log(Z_x(\ell)/K(x))|&\le C' L_C,\\
 K(x)^{-1}\sum_i E_i^k e^{-t E_i}&\le C'_k L_C\qquad(k=1,2,\ldots)
 \end{split}                                                       \tag{41}
\]
于 \(\chi_n>0\) 上，其中 \(C,C',C'_k\) 可依赖形状盒和所用阶数。
第一行的上端由最小等边盒逐轴伸长，每轴上升至多对应的体积增量乘该最小边长的
三紧轴压力，下端则再伸到最大等边盒。两个等边盒的差由 \(F'=4(b-M)\) 控制。
用 \(b(x+v)\le e^{4(v-w)} b(x+w)\) 对 \(w\in[v-1,v]\) 积分即可控制单点。
第二行由 \(Z_x(t/2,\mathbf L)-Z_x(t,\mathbf L)\) 和第一行推出。
为此先把紧盒加宽，所有比较在同一张表内。

取平均极限
\[
       G(\ell)=\lim_n [\mathcal F_x(\ell)-F(x)]_n,\qquad
       h(\mathbf L)=\lim_n [h_x(\mathbf L)]_n .
\]
\(G(\mathbf1)=0,\ h(\mathbf1)=1\)。
存在共同子列在开正象限的每个紧集上一致收敛，\(G\) 还可连同各偏导数一起收敛。
确实，各坐标可轮作时间，(41) 给一阶和纯二阶导数的平均绝对上端。
一阶导数用一阶小割线一致逼近即可同时得到横向连续性和收敛。
\(h\) 用每个空间坐标的凸性和略宽紧集的上端。
需要高阶纯导数时同理，或用以下的正测度。
交换坐标的对称性保留。改变积分变量并用 (40)、(41)，有
\[
       G(c\ell)=G(\ell)+\lambda\log c,\qquad h(c\mathbf L)=c^{-1}h(\mathbf L).
                                                                    \tag{42}
\]
第一式中，\(\mathcal F_{x+\log c}(\ell)-F(x+\log c)\) 的平移费用为 \(o(1)\)，
而 \([F(x+\log c)-F(x)]_n\) 用 \(\int_0^{\log c}[F'(x+v)]_n\,dv\)。
对 \(F'\) 也可直接用 \(|\chi'_n|\le1/n\) 和 \(\int|F'|=O(H_n)\) 估平移费用。

## 36　每一个正能窗的必经份额

在 \([0,\infty)\) 上取局部有限正测度
\[
       \nu_{n,\mathbf L}=\left[K(x)^{-1}\sum_i E_i\,\delta_{E_i}\right]_n .
\]
所有有限能编号都保留，重根照计，无穷根给零。由 (41) 和短时比较，可取模糊极限
\(\nu_{\mathbf L}\)，且所有 \(t>0\) 下的指数矩
\(\int e^{-tE}d\nu\) 收敛。精确有
\[
              \partial_t G(t,\mathbf L)
                           =h(\mathbf L)-\int e^{-tE}\,d\nu_{\mathbf L}.      \tag{43}
\]
因为 \(Z_x\) 替回 \(K\) 只付 \(O([L_C^2]_n)\)。由指数矩的唯一性，沿前述子列
每个 \(\mathbf L\) 都有唯一极限，且随 \(\mathbf L\) 弱连续（先以任意正时间倾斜）。
原子 \(\nu_{\mathbf L}(\{0\})\) 暂不删掉。

取非负光滑 \(\phi\) 紧支于 \((0,\infty)\)，令 \(f(E)=\int_E^\infty\phi\)。
在支撑上由 [横轴根比较 (R2)](../../2026-12-12/physical-thermal85/ROOTS.md)
\[
       \partial_x E_i\ge-2E_i-o(1) .                              \tag{44}
\]
具体，三轴同伸，各自的相对速度下端为 \(-1/(1-\alpha)\)，时间单位增长再加一。
左比较点取各轴长度的 \(\alpha=1/n\) 倍。由三紧轴压力单调，所有加性费用
至多 \(O_{\mathbf L}(n^3 b(x-\log n+\log l_*))=O_{\mathbf L}(1/n)\)，
\(l_*>0\) 可取成形状下端与一的较小者。支撑上的 \(x\) 早已留出 \(3n\) 以上的余量。
只用有序能级的局部 Lipschitz 性，取几乎处处的导数。

被积函数 \(C_f=K^{-1}\sum_i f(E_i)=f(0)+O_{\phi}(L_C)\)，
由 \(|f(E)-f(0)e^{-E}|\le C E e^{-E/2}\) 及 (41)。
故 \([\partial_x C_f]_n=o(1)\)，对常数项先精确消掉。
又 \([(\log K)'C_f]_n\to\lambda f(0)\)，因为
\(|(\log K)'|\le C(b+M+b(x-\log 2))\)，且 \(L_C\) 在支撑上一致小。
于是
\[
    \lim_n\left[K^{-1}\sum_i(-\partial_x E_i)\phi(E_i)\right]_n
              =\lambda\int\phi(E)dE .
\]
导数只需在紧支上求和；局部截断无余项。由 (44)，
\[
 \boxed{\displaystyle \nu_{\mathbf L}=\frac{\lambda}{2}\,dE
                           +\sigma_{\mathbf L},\qquad \sigma_{\mathbf L}\ge0.}      \tag{45}
\]
先得开半轴式，零点沿用可能的非负原子。一个低能级即使反复穿过同一窗，
上式也只计它在尺度轴上的净变化。
