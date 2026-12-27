# 同两份都能带速度的局部估计

2026-12-17，TD1–14。沿 [式 (29)](../physical-stride168/INPUT.md)、[SH5–14](../physical-shell169/DUAL.md)。这里只用有限格。后页取同一历史的 [PC1、PC2](../physical-count175/COUNT.md)。在整篇中只有两份真实场。

## 1　归一化

普通同比四圆，基本 \(SU(2)\)，正边取单位三球概率 Haar，实部半迹，每个正向面一次。\(8\mid L,\ V=L^4,\ B=V/256\) 是 \(4^4\) 粗胞数。\(M\) 留给原号数。用缩放右不变架 \(D_i=\beta^{-1/2}\partial_i\)，其速度为 \(v_eU_e/\sqrt\beta\)。独立的 \(U,Z\sim\rho\)，写
\[
 Y=\beta\sum_p(1-\operatorname{Re}P_p),\qquad
 \rho=e^{-Y}/\!\int e^{-Y},\quad f=DY,\quad
 \delta=D_\rho^*,\quad H=\delta D,\quad P_s=e^{-sH},\quad y=Y/\sqrt B .
 \tag{TD1}
\]
双份的 \(D,\delta\) 用乘积，作用为 \(Y_1+Y_2\)。列二范合计全部指标。\(K\) 是原角向回文 \(Q_0Q_1Q_2Q_3Q_2Q_1Q_0\)，中央色 \(C\) 预定，每一对同名根给其余根及该对各自六钉内积之和重抽。写
\[
 T=(K\otimes K)P_{\diamond,C}(K\otimes K),\qquad
 \mathcal D_k(v)=\langle v,(1-T^k)v\rangle,\qquad
 \mathcal L_k=1-\Gamma_k .
 \tag{TD2}
\]
令 \(G\) 是两份所有单根角向亏投影与中央色同名根对亏投影之和，每项一次。用 SH5、6 的两个结论
\[
 \begin{split}
 \mathcal D_k(v)&\asymp\inf_w\{\|v-w\|^2+k\langle w,Gw\rangle\},\\
 \mathcal D_k(Jh)&\le C\mathcal L_k,\quad
 h=e_A,\quad Jh=h(U)-h(Z),\quad p_j=\Pr(A=j)\asymp M^{-1}.
 \end{split}\tag{TD3}
\]
\(\Gamma_k\) 为 \(a_i\wedge a_j=(a_i\otimes a_j-a_j\otimes a_i)/\sqrt2\)，\(a_j={\bf1}_{A=j}/\sqrt{p_j}\) 的 \(T^k\) 留存对 \(i<j\) 的平均。下面有时用 \(\mathcal D_k(h(U))\le C\mathcal L_k+C/M\)。确实两端有序号对若有变化，楔积符号或位置变了，或两端均为同号起点与同号末点。后一项概率至多 \(\sum p_j^2\)。在 [TD25](ENERGY.md) 只用 TD3，没有这个加项。

## 2　两份都在微分时的小分母

沿 SH10 给粗胞 \(x\) 取 \(b^4\) 根起点为 \(4x+4z,\ z\in\{0,\dots,b-1\}^4\) 的时间边 \(e\)，各取平移一格的平行私边 \(p(e)=e+\hat 1\)。在同份内记
\[
 u^2=\sum_e |f_e|^2,\qquad
 A_e=D_{p(e)} f_e,\qquad Z_{p(e)}=A_e^\top f_e .
 \tag{TD4}
\]
这里 \(Z_{p(e)}\) 临时指三向速度。原面给一个正交双线性项，故 \(\|A_e\|_{\rm op}\le1,\ |A_e|_{\rm HS}^2=2+(\operatorname{Re}P)^2\)。可在两座四元数球的切超平面中取共同的二维子空间核对。私边只碰一个所选 \(e\)。于是
\[
 |Z|\le u,\quad D_Z u^2=2|Z|^2,\qquad
 {\rm div}_{\rm Haar} Z
   =\sum_e |A_e|_{\rm HS}^2+\sum_e f_e\cdot\sum_{i\in p(e)}D_i^2 f_e
   \ge 2b^4-C_b u.
 \tag{TD5}
\]
这是缩放架下的散度。私边的二次项用同球线性坐标的 Laplace 根三，或固定邻域的导数上端。

**带任意系数的逆矩。** 对整数 \(1\le r\le b^4/2\)，任意光滑列 \(v\) 可以读两份全部原场，有
\[
 \boxed{\quad
 E u^{-2r}|v|^2
     \le C_{b,r}\sum_{\ell=0}^{r}\ \sum_{I\in\mathcal J^\ell}
                           E|D^I v|^2 .
 \quad} \tag{TD6}
\]
\(\mathcal J\) 只含这批私边的方向。与 SH11 的区别是右侧不要求系数独立、逐场有界或有高于二阶的概率矩。

为证，在 Haar 散度中用 \(Z(u^2+\varepsilon^2)^{-r}\)，把原密度与 \(|v|^2\) 留作测试。置 \(t=(u^2+\varepsilon^2)^{1/2}\)。TD5 及 \(|Z|^2/t^2\le1\) 给
\[
 (2b^4-2r)E t^{-2r}|v|^2
 \le E t^{1-2r}|v|\{(C_b+|f_{\mathcal J}|)|v|+2|D_{\mathcal J}v|\}.
 \tag{TD7}
\]
Young 后吸收，余下的 \(t^{-2(r-1)}\) 对 \(v,D_{\mathcal J}v,f_i v\) 用归纳。私边力正阶导数逐项有界。未微分的 \(f_i\) 用 SH12，即
\(\|f_i z\|^2\le C(\|z\|^2+\|D_i z\|^2)\)，只多一阶且仍在 \(\mathcal J\)。得出与 \(\varepsilon\) 无关的 TD6，再按单调收敛。含两个邻域的倒数时，用 \(u^{-a}v_0^{-a}\le (u^{-2a}+v_0^{-2a})/2\) 后各算一次。没有对两片相交邻域取独立乘积。

## 3　逐项接到允许的投影

对两份上的任意光滑速度列 \(A=(A_1,A_2)\)，记
\[
 \begin{gathered}
 a_{\alpha x}=\sum_{i:x(i)=x} f_{\alpha i} A_{\alpha i},\qquad
 a_\Sigma=a_1+a_2,\qquad F=K_*a_\Sigma,\quad
 K_*=\nabla_{\rm lat}\Delta_{\rm lat}^\dagger,\\
 \mathcal N(A)=\sum_{j=0}^d\|D^j A\|^2,\qquad
 \mathcal G_\Sigma(A)=E|F|^2
     =\sum_{\theta\ne0}\omega_\theta^{-1}E|\widehat{a_\Sigma}(\theta)|^2 .
 \end{gathered}\tag{TD8}
\]
正边起点归粗胞 \(x(i)\)。\((\nabla_{\rm lat}p)_{x,\nu}=p_x-p_{x+\hat\nu}\)，\(\Delta_{\rm lat}=\nabla_{\rm lat}^*\nabla_{\rm lat}\)，逆掉常列，\(\omega_\theta=4\sum_\nu\sin^2(\theta_\nu/2)\)。格 Fourier 用 \(B^{-1/2}\) 酉归一。\(d\) 是固定充分大整数。单份的同量写作 \(a(A),\ \mathscr G(A)=|K_*a(A)|^2,\ \mathcal G(A)=E\mathscr G(A)\)。

假设 \(\sum_x a_{\Sigma x}=0\) 逐场成立。则
\[
 \boxed{\quad
 |\langle w,\delta A\rangle|^2
  \le C\langle w,Gw\rangle[\mathcal N(A)+\mathcal G_\Sigma(A)] .
 \quad}\tag{TD9}
\]
两份均可承载非零速度，两份均可出现在各速度的系数中。给每份 \(\alpha\) 的粗胞取 SH10 的 \(R_{\alpha x}=\sum_{i\in I_x} f_{\alpha i}D_{\alpha i}/u_{\alpha x}^2\)，于是 \(R_{\alpha x}Y_\alpha=1\) 几乎处处。对光滑测试，恒等分解为
\[
 \begin{split}
 A\cdot D={}&
 \sum_{\alpha,i} A_{\alpha i}
       (D_{\alpha i}-f_{\alpha i}R_{3-\alpha,x(i)})\\
 &+\sum_x a_{2x}(R_{1x}-R_{2x})+
    \sum_{x,\nu}F_{x,\nu}(R_{2x}-R_{2,x+\hat\nu}).
 \end{split}\tag{TD10}
\]
这里 \(\nabla_{\rm lat}^* F=a_\Sigma\) 用过总和为零。第一行是异份，第二行先异份、后同份。所涉同份根只可能重合或不共面。每个括号均按 [RT27、29](../physical-return171/RETURN.md) 及 SH7–9 展开，以原单根角向场或预定色同名对基本场作末字。它们使各自条件期望的像不动。

下面说明怎样在两份都用作变量时支付这些字。相邻格点距离和字长至多 \(C_0(1+b)\)，其他系数仅含固定邻域内的原力、其有界正阶导数及 SH8 中有界的逆。分部后 \(f/u^2\) 的 \(r\) 阶指定导数至多 \(C_r(1+u^{-1-r})\)，至多两个这样的因子。先定 \(b\) 大，使倒数总次数在平方、合并和向上取偶后仍小于 \(b^4\)。以 TD6 消去全部小分母，再用 SH12 消去剩余局部力。两步只需固定邻域内有限阶缩放导数，不增加 \(b\) 所定的原字长。可先用 \(f/(u^2+\varepsilon^2)\) 于分解右边，伴随的各项在 TD6 给出的可积支配下以二范收敛。取极限才要求 TD10 左右相等。

对 \(F\) 的零阶保留 \(\mathcal G_\Sigma\)。若出现一个或更多局部导数，按 [RT26、30](../physical-return171/RETURN.md) 有
\[
 \sum_{x,\nu}\ \sum_{\substack{|I|=j\\ I\ {\rm 近}\ x}}\|D^I F_{x,\nu}\|^2
       \le C_j\sum_y\|D^j a_{\Sigma y}\|^2
       \le C_j'\sum_{l=0}^{j+1}\|D^l A\|^2,\qquad j\ge1 .
 \tag{TD11}
\]
前式用四维卷积行平方和有界，首个导数槽只近固定个 \(x\)，两份标签只多二倍。其余槽可放至全格。后式再用 SH12。最后按 SH14 将所有末投影归组，每个末投影只遇固定个局部字。由光滑稠密性得到 TD9。

任意有限个这种切向列可以先相加。取 \(g=\sqrt m\,\delta A\)，用 TD3，在 \(v-w\) 处用 \(\|g\|\)，在 \(w\) 处用 TD9，有
\[
 |\langle v,g\rangle|^2
 \le C\mathcal D_k(v)\{\|g\|^2+(m/k)
                       [\mathcal N(A)+\mathcal G_\Sigma(A)]\}.
 \tag{TD12}
\]
从这里起默认 \(k=m=m_A\)。以上步骤只用总和为零来分解试验方向，最后逐对保持了真实标量。

## 4　哪一个空间乘子会留下

双份真核从独立原场启动，随后没有补抽伙伴。给单份无列指标的一形式 \(R\)、单份列 \(W\)，写 \(C_R=Dy\cdot R,\ C_W=Dy\cdot W\)，在两个场上取
\[
 A_1=C_R(Z)W(U),\qquad A_2=-C_W(U)R(Z).
 \tag{TD13}
\]
两份作用速度分别为 \(\sqrt B C_R C_W,-\sqrt B C_W C_R\)，总和为零。且
\[
 \begin{split}
 \delta A &=C_R\delta W-C_W\delta R,\\
 \mathcal G_\Sigma(A)&\le
   2\|C_R\|^2\mathcal G(W)+2\|C_W\|^2\mathcal G(R).
 \end{split}\tag{TD14}
\]
散度从不微分另一份的系数。若 \(R\) 在粗平移下等变，空间式可去两倍并取等号。因 \(E[C_R K_*a(R)]\) 逐行平移不变且行指标每方向求和为零。需要注意的是 \(\mathcal N(A)\) 仍微分两侧系数。下一页用原一形式的距离矩支付，未采用 [ED57](../physical-drift175/CURRENTS.md) 的额外两份储备。
