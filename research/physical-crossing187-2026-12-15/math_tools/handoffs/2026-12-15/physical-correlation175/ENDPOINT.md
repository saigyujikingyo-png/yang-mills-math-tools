# 从两张分界片缩到对径的一张片

2026-12-17，EW1–13。沿[普通 S1](../physical-spectra116/RECORDS.md)、[原历史](../../2026-12-12/physical-rg83/INPUT.md)、[EC1–9](../physical-echo174/SETUP.md)、[EC43–46](../physical-echo174/BITS.md) 和 [EC66–70](../physical-echo174/SHORT.md)。下文 \(K\) 表示可变的固定常数。条件律一直取实际原方盒。

## 1　限序、两条缝与逐号筛选

保留指定支撑相、首根一份、共同四体积减法、全 Gauss 热迹、整数标记与重数。令 \(u_n=2^nu_0\)。在空间 \(u_n(4,8,32)\) 读出首根归零的热迹及
\[
 X=K_n(1)^2/K_n(2)\to\infty,\qquad
 X\big[K_n(1)K_n(3)/K_n(2)^2-1\big]=O(1),\qquad \ell=\log X .
 \tag{EW1}
\]
工作格是同史的 \(L^4\) 周期方盒，\(L a_{\rm lat}=16u_n,\ 8\mid L\)。正边 \(SU(2)\) 用单位三球与概率 Haar，反向取逆。每正面一次，\(\Re P_p\) 取实部半迹，
\[
 S=\sum_p(1-\Re P_p),\quad \rho=e^{-\beta S}/Z,\quad
 {\cal D}=\beta^{-1/2}d,\quad H_0={\cal D}^*_\rho{\cal D}.
 \tag{EW2}
\]
先固定有限物理前缀、几何和精度，在充分晚参考外盒中取各自充分细的相容原格，随后扩原外盒，最后增长物理层。所需 \(L\ge X\) 或更强的充分细条件在这一次序内选取。\(X\) 与 \(L\) 没有任意对角的联合极限假设。

把本工作圆整周归一为一。普通物理传递用 [B1](../physical-bands140/README.md) 的 \(W_t=e^{ct}T_t\)，\(c=\log(\operatorname{Tr}T_1/\operatorname{Tr}T_2)\)，\(T\) 在工作空间首根归零。用 [W2](../physical-wide119/README.md) 与 EC2 的同史比较。在所用各固定正热长及邻近实际格步，
\[
 X_c=\operatorname{Tr}W_1=X+O(1),\quad
 \operatorname{Tr}W_t=X+O(1),\quad
 \|W_t\|_{\rm op}+\|W_t-W_{t'}\|_{\rm HS}\le K .
 \tag{EW3}
\]
短余弧 \(W_\delta\) 只需算子范数上界。零长度按恒等。非零根写 \(e^{t\lambda},\ \lambda\le K\)。以下若比较 \(W_u,W_{u'}\) 的算子范数差，两个长度均有固定正下端，使用 \(\sup_{\lambda\le K}|\lambda|e^{u\lambda}<\infty\)。核逐点的非负性只在真实整数步使用。

按 [CF1](../physical-clock160/README.md)，\(A=a(U_{-L/8},U_{L/8})\)，\(A'=a(U_{3L/8},U_{5L/8})\)。四张空间片沿工作圆交替相距 \(L/4\) 格。每一对内部的短弧是 \(L/4\)，其余弧是 \(3L/4\)。同时保留两对时，两组之间的两个空隙**各**为 \(L/4\)。这也等于物理 \(4u_n\)。\(L/2\) 只表示两对中心相距。记 \(I_j={\bf1}_{A=j}\)，\(M=X+O(1)\)，\(3/(4M)\le p_j=E I_j\le5/(4M)\)。用 B11、B12 和 [FO1](../physical-fisher159/README.md) 的点规不变、交换对称版本。相距任一所用固定正距且至多四分之一周的两片仍用同一 \(a\)。与 \(A\) 的错率和均匀全平移错率均为 \(O(1/X)\)。两片同步作全部空间平移后取票数最多者，平票取最小号，记 \(a^\sharp\)。插入一个均匀全平移作中介即可把仅空间平移的平均错率控在同阶，故 \(a^\sharp\) 仍有上述错率。

沿 EC66 取
\[
 t_h=\lfloor hL/14\rfloor,\quad b=\lfloor L/256\rfloor,\quad
 \sigma=b/L,\quad d=4\sigma,\quad
 i=\lceil L/31\rceil,\quad o=\lfloor L/29\rfloor,\qquad
 \delta=\tfrac12-32d .
 \tag{EW4}
\]
一胞长 \(4b\) 格，只在第 \(b,3b\) 格读 \(a^\sharp\)。每个 \(t_h\) 两侧最先各两胞都报 \(j\) 记 \(B_h=j,\ J_{hj}=1\)。不一致报零。每侧再接三十胞。给 \(B_h=j>0\)，该侧延长臂至少一胞没报 \(j\) 记 \(Y_\pm=1\)，给零号两位恒为零。左右最远读片之间经过对径点的缝长 \(2b+2\delta L\)，其中 \(0\le\delta L=L/2-128b<128\)。中心与两臂实际读片间各有 \(2b\) 空隙。\(t_{h+7}-t_h=L/2\) 精确成立。\(14\mid L\) 和 \(256\mid L\) 均不需要。下文无下标时以 \(h=0\) 为中心，写 \(B=B_0,\ T_j=\Pr(B=j),\ P^{(j)}=\rho(\cdot\mid B=j),\ E_j=E_{P^{(j)}}\)，\(q_j=E_jY_+=E_jY_-\)。

半周核用
\[
 H_j=W_\sigma(W_{2\sigma}\circ{\bf1}_{a^\sharp=j})W_\sigma,
 \quad t=\tfrac12-2d,\quad
 A_j=H_j^2 W_t,\quad D_j=H_j^{32}W_\delta,\quad N_j=A_j-D_j .
 \tag{EW5}
\]
\(\circ\) 是逐点乘积。\(H_j\) 对称，逐点非负，允许负根。\(A_j\) 是带本侧两胞中心约束的核，\(D_j\) 再约束本侧全部延长胞，\(N_j\) 要求本侧失败。三核均逐点非负。

任给小的固定 \(\omega>0\)，有共同号集 \(J_*\)，\(p(J_*^c)\le\omega\)。以下各界在该集上统一成立，常数可依赖 \(\omega\)。令 \(\Pi_{\mathscr G}\) 为全平移与点规平均，有
\[
\begin{gathered}
 T_j\asymp p_j\asymp X^{-1},\quad q_j\le K/X,\quad
 \sum_{h=0}^{13} E_\rho|J_{hj}-I_j|^2+
       \|(1-\Pi_{\mathscr G})I_j\|^2\le K/X^2,\\
 H_j f_j=\nu_j f_j,\quad f_j\ge0,\quad
 \|f_j\|=1,\quad P_j=|f_j\rangle\langle f_j|,\quad
 |\nu_j-1|\le K/\sqrt X,\qquad
 \|H_j^k-\nu_j^k P_j\|_{\rm HS}\le K/X\quad(2\le k\le32).
\end{gathered}\tag{EW6}
\]
确实 EC8 的 \(R_j\) 取门槛 \(K_\omega/X\)，另将 \(X\|(1-\Pi_{\mathscr G})I_j\|^2\) 和 \(X T_j q_j\) 加入筛选，两者的和分别有界。由 EC7、EC3 第二式，主根至多一条。其余根平方和 \(O(1/X)\)，故其四次和 \(O(X^{-2})\)。若无主根则 \(\|A_j\|_{\rm HS}^2=O(X^{-2})\)，与下一节的 \(X_c T_j\asymp1\) 矛盾。对非负核取绝对值不减 Rayleigh 商，故可取 \(f_j\ge0\)。这只用到 EC67，未把 \(W_\delta\) 与单位的全空间范数差看成 \(o(1)\)。同时按 [EC17](../physical-echo174/PROPAGATION.md) 再筛 \(|\langle f_j,W_{1/2} f_j\rangle-1|\le K_\omega/\sqrt X\)，也只付任意小的固定删号质量。

## 2　两臂共用的随机失败率

令 \(\xi=U_0,\ V=U_{L/2}\) 为两张完整空间片。给定 \(\xi,V\) 后两条半周真桥独立，中心事件是对两半各自施加的条件。交换两片的 \(a^\sharp\) 不变，故在 \(P^{(j)}\) 下给定这两片后两臂各以同一概率 \(\pi_j\) 失败，且条件独立。于是
\[
 dP^{(j)}_{\xi,V}=\frac{A_j(\xi,V)^2}{X_c T_j}\,d\xi\,dV,\quad
 X_c T_j=\|A_j\|_{\rm HS}^2,\quad
 \pi_j=\frac{N_j(\xi,V)}{A_j(\xi,V)},\qquad
 c_j=\operatorname{Cov}_j(Y_-,Y_+)=\operatorname{Var}_j\pi_j .
 \tag{EW7}
\]
用原片底测度，零分母填零。这里 \(c_j\) 就是 EC43。记
\(\psi_j(V)=E_j(Y_+\mid V)=E_j(Y_-\mid V)\)。则
\[
 \boxed{\quad
 E_j|\pi_j-\psi_j(V)|^2\le K/X^2,\qquad
 0\le c_j-\operatorname{Var}_j\psi_j(V)\le K/X^2 .
 \quad}\tag{EW8}
\]
证明置 \(g=\nu_j^2 W_t f_j,\ h=\nu_j^{32}W_\delta f_j\)。
因 \(t=30d+\delta\)，\(W_d\ge H_j\) 逐点，故 \(g\ge h\ge0\)。用 \(r(V)=1-h(V)/g(V)\) 作预测，零分母取零。EW6 给
\[
 \|A_j-f_j\otimes g\|_{\rm HS}+
 \|D_j-f_j\otimes h\|_{\rm HS}\le K/X.
\]
逐点乘 \(1-r\in[0,1]\) 是核平方范数的收缩，\((1-r)(f_j\otimes g)=f_j\otimes h\)。故
\(
 X_c T_j E_j|\pi_j-r|^2=\|(1-r)A_j-D_j\|_{\rm HS}^2\le K/X^2
\)。
用最优预测及方差分解得 EW8。论证没有消去对径片。

给对径整片 \(V\) 后，两位的条件协方差等于 \(\operatorname{Var}_j(\pi_j\mid V)\)。二元联合律与条件边缘积的 TV 为该数的两倍。用最大耦合，两个四字母变量不同率为 \(e\) 时，给其中一个，另一个的条件熵至多 \(H_2(e)+e\log3\)。将这个界用于两律熵差，再用凹性和 EW8，得
\[
                 I_j(Y_-;Y_+\mid V)\le K\ell/X^2 .
 \tag{EW9}
\]
这里及下页 \(I_j(\cdot;\cdot\mid\cdot)\) 专指 \(P^{(j)}\) 下的信息量，\(I_j\) 单独出现仍为原号指示。此式仅在筛后号上成立，不能将未筛号的代价也报成同阶。

## 3　给一段厚壁时两半仍可比较

取整数 \(0\le w\le b/2\)，\(\varepsilon_w=w/L\)。令 \(\mathcal H_w\) 给 \(\xi\) 及 \([L/2-w,L/2+w]\) 内两端均在其中的全部原边，含两端片。任一侧的事件 \(E\) 只要实际读数止于距对径点至少 \(b\) 步，且只在本侧，记 \(r_w=E_j({\bf1}_E\mid\mathcal H_w)\)。则
\[
              E_j(r_w-r_0)^2\le K\varepsilon_w .
 \tag{EW10}
\]
证明以正侧为例。令 \(N(w)\) 为从 \(\xi\) 到先遇到的端片的半周核，包含本侧中心约束和事件 \(E\)。\(A(w)=H_j^2 W_{t-\varepsilon_w}\) 不约束 \(E\)。沿余下那一侧合拢得 \(A(-w)=H_j^2 W_{t+\varepsilon_w}\)。真桥与条件分解给
\[
 X_c T_j E_j r_w^2
   =\iint \frac{N(w)^2}{A(w)}A(-w),\qquad
 \left|X_c T_j E_j r_w^2-\|N(w)\|_{\rm HS}^2\right|
   \le \|N(w)\|_{\rm HS}\|A(-w)-A(w)\|_{\rm HS}.
\]
这里平方与除法逐点，且 \(0\le N(w)\le A(w)\)。\(A\) 的范数差是 \(O(\varepsilon_w)\)。将本侧核在距对径 \(b\) 步处截开，前段逐点受 \(H_j^2 W_{t-\sigma}\) 支配，HS 范数有界。末段空弧由 \(\sigma\) 变为 \(\sigma-\varepsilon_w\ge\sigma/2\)，EW3 给 \(\|N(w)-N(0)\|_{\rm HS}\le K\varepsilon_w\)。在零厚度上积分正好是核平方。条件期望的平方范数差即 EW10。左右两侧给 \(\mathcal H_w,B=j\) 后独立，厚壁时失败率可以不同。特别地
\[
       \pi_\pm^w=E_j(Y_\pm\mid\mathcal H_w),\qquad
       E_j|\pi_\pm^w-\psi_j(V)|^2\le K(X^{-2}+\varepsilon_w).
 \tag{EW11}
\]
用的都是两段固定正长的差商。没有要求裸格宽 \(w\) 本身对应的热迹有统一上端。

## 4　六个近邻没有对齐三十胞的处理

取源 \(t_h\)。每侧依次看 \(t_{h\pm1},\ldots,t_{h\pm6}\) 的 \(B_l\)，其中至少一处不报 \(j\) 记 \(D_\pm^{\rm near}\)。以下量按源平移。最早一组距中心 \(1/14-2d+O(1/L)>2d\)。最远组的外端距中心至多 \(6/14+2d+O(1/L)<30d\)，因为
\[
       1/14-4/64=1/112,\qquad 28/64-6/14=1/112 .
 \tag{EW12}
\]
两端正余量吸收取整。因此本侧六组不碰本侧最先两胞和最后两胞。不要把六组当作三十胞的子串。

令 \(E_\pm=D_\pm^{\rm near}\cap\{Y_\pm=0\}\)。其半周核具有形式
\(G=H_j^2 R H_j^2 W_\delta\)，其中 \(R\) 受中段普通核逐点支配，\(\|R\|_{\rm op}\le K\)。EW6 给
\(\|G-a f_j\otimes W_\delta f_j\|_{\rm HS}\le K/X\)，
\(a=\nu_j^4\langle f_j,R f_j\rangle\ge0\)。由 EW6 中近邻的错号率，
\(\langle A_j,G\rangle_{\rm HS}=X_c\Pr(B_h=j,E_\pm)\le K/X\)。
而 \(A_j\ge D_j\) 逐点，配 \(f_j\otimes W_\delta f_j\) 至少得
\(\nu_j^{32}\|W_\delta f_j\|^2\ge c>0\)。
最后一步用 \(W_d f_j\ge\nu_j f_j\) 与 \(W_d=W_{d-\delta}W_\delta\)，充分细时 \(d>\delta\)。因此 \(a\le K/X,\ \|G\|_{\rm HS}\le K/X\)。由 EW7 的同样积分和 EW10，
\[
 \boxed{\quad
 E_j\!\left[E_j({\bf1}_{E_\pm}\mid\mathcal H_w)^2\right]
                  \le K(X^{-2}+\varepsilon_w).
 \quad}\tag{EW13}
\]
这里用的是条件概率的二阶矩。仅有原事件概率 \(O(1/X)\) 会丢掉最后的幂次。
