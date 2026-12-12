# 近中心图中的一个软方向

使用 [ROOTS (1022)–(1024)](ROOTS.md) 的近中心情形。取 \(\eta_0,\eta_1\) 为充分小的群常数。已作固定规变并除去中心缝，对该图用单位元指数坐标 \(X\)，故
\[
       X=v+w,\quad v\in H,\quad w\in K,\qquad
          \max_e|X_e-(v_0+h)_e|\le C r,\qquad
                  \delta=C_3\sqrt V r .
\]
取 \(C_3\) 充分大，整个图满足 \(\|v\|_2,\ \|w-h\|_2\le\delta\)。图可放宽到所列逐边闭盒。记 \({\cal F},\Pi\) 如 (1024) 后，\(2S(e^X)=\|{\cal F}(X)\|_2^2\)。有
\[
              V a\le\sqrt V R_0\ll1,\qquad
           La\ll1,\qquad L^2\delta\le C\eta_1 L^{-5/2}\ll1 .
\]
本页证明整个图的压缩范数满足
\[
       \boxed{\quad \log\|1_{\rm chart}B_\beta 1_{\rm chart}\|
                 \le -F_0-c D_1(U)/L+C L^3 r .\quad}                \tag{1025}
\]
常数对任意 \(L_i\ge4\) 一致。若仅在固定距离外使用 [SPECTRAL (1018)](SPECTRAL.md)，可以跳过本页。此处处理中心距离与 \(\beta\) 一起缩小的区域，不能再直接损失 \(O(\sqrt r)\)。

## 1　硬方向的中心和冻结矩阵

在整球 \(\|w-h\|_2\le\delta\) 上可以解
\[
 \begin{gathered}
      \Pi{\cal F}(v_*(w)+w)=0,\qquad v_*(h)=0,\qquad v_*(w)\in H,\\
      \|v_*(w)\|_2\le C L(a+\delta)\|w-h\|_2,\qquad
                \|D v_*(w)\|\le C L(a+\delta).
 \end{gathered}                                                     \tag{1026}
\]
确实 \(C_I:H\to\operatorname{im}C_I\) 的逆范数至多 \(C L\)，将 \(v\mapsto v-(C_I|_H)^{-1}\Pi{\cal F}(v+w)\) 限制到 \(\|v\|_2\le2\delta\)，其 Lipschitz 常数至多 \(C L(a+\delta)\)，可令小于 \(1/4\)。在 \(v=0\) 时用 \(\Pi{\cal F}(h)=0\) 和 \(C_I(w-h)=0\) 积分得到同一系数乘 \(\|w-h\|_2\)。这是压缩自映射。隐式求导时 \(\Pi{\cal F}'(v_*+w)|_K\) 的范数也至多 \(C(a+\delta)\)，得最后一项。

令 \(J_h=\Pi{\cal F}'(h)|_H,\ H_h=J_h^*J_h\)。这些算子平移等变，且对 \(H\) 的每个非零动量 \(p\)，
\[
      c\kappa_p^2 I\preceq H_h(p)\preceq C\kappa_p^2 I,\qquad
         \tfrac12\operatorname{Tr}_H \omega(H_h)\ge F_0-C V a^2 .
                                                                    \tag{1027}
\]
第一项用 \(\|J_h-J_0\|\le C a\) 及 \(La\) 小。第二项需要保留一次项的抵消。为此取奇函数
\(\phi(s)=2\operatorname{arsinh}(s/2)\)，在全实轴递增且二阶导数有界。对线性算子 \(J\) 置
\(\mathcal B(J)=\left(\begin{smallmatrix}0&J^*\\J&0\end{smallmatrix}\right)\)，
令 \(Q\) 为 \(\mathcal B(J_0)\) 正谱空间的等距嵌入。其维数为 \(\dim H\)。按极小极大原理，\(J_h\) 的各奇异值降序控制 \(Q^*\mathcal B(J_h)Q\) 同序本征值。设 \(Y_0=Q^*\mathcal B(J_0)Q,\ Y=Q^*\mathcal B(J_h)Q\)，有
\[
 \operatorname{Tr}\omega(H_h)\ge\operatorname{Tr}\phi(Y)
 \ge\operatorname{Tr}\phi(Y_0)
      +\operatorname{Tr}\phi'(Y_0)(Y-Y_0)-C\|Y-Y_0\|_{\rm HS}^2.
\]
迹 Taylor 下端可在两份本征基间以重叠内积的模平方加权逐项使用标量 Taylor，二次余量和恰为 Hilbert–Schmidt 距离平方。零点迹为 \(2F_0\)，每个非零动量有两份横极化。\(J_h-J_0\) 的 Hilbert–Schmidt 平方至多 \(CVa^2\)，去掉线性项后的算子范数至多 \(C a^2\)，由局部面导数和 \(\|\Pi\|=1\) 即得。迹中关于 \(h\) 的一次项在共同常值规变下不变，因为 \(\Pi\) 及 \(\mathcal B(J_0)\) 的正谱投影都与它对易。各轴上的伴随不变实线性式为零，因李代数由交换子张成。剩余误差至多 \(CVa^2\)，这证明 (1027)。该论证未除以最小正频率来估计二阶迹。

## 2　逐截面的二次下界

固定 \(w\) 及此截面内的 \(X\)，令 \(X_*=v_*(w)+w,\ u=v-v_*(w)\)。对每张空间面 \(p\) 定义只依赖 \(w\) 的非负权
\[
           t_p(w)=\sum_{e\in p}
                  \big(Cr+|(v_0)_e|+|(X_*-h)_e|\big).
\]
由逐边盒限和 (1024)、(1026)，
\[
      \max_p t_p\le C\delta,\qquad
      \sum_p t_p\le C V r,\qquad
      \Big(\sum_p t_p^2\Big)^{1/2}\le C\delta .
\]
在 \(X_*\) 到 \(X\) 的整段上，每面的微分与在 \(h\) 处的差只读四根边，因此
\[
   {\cal F}(X)-{\cal F}(X_*)={\cal F}'(h)u+e,\qquad
                     |e_p|\le C t_p\sum_{j\in p}|u_j|.
\]
由 (1026)，\(\Pi{\cal F}(X)=J_h u+\Pi e\)。在平方交叉项中
\(\langle J_h u,\Pi e\rangle=\langle J_h u,e\rangle\)。
对每面用两数乘积界，得
\[
 \begin{split}
       \|\Pi{\cal F}(X)\|_2^2
          &\ge\langle u,(H_h-E_w)u\rangle ,\\
     \langle u,E_w u\rangle
          &=C\sum_p t_p
                      \left(|(J_hu)_p|^2+\sum_{j\in p}|u_j|^2\right).
 \end{split}                                                       \tag{1028}
\]
增大固定常数即可。重要的是 \(E_w\succeq0\) 不依赖待积分的 \(v\)，即使 \(v\) 在本截面的逐边摆动不小，也已由 \(X\) 的逐边盒限和 \(X_*\) 共同控制。

对任意单位均值面测试 \(\mathcal L\)，即只取一个面方向、一个单位环境分量并在全部位置以 \(V^{-1/2}\) 求和，\(\mathcal L\Pi=0,\ \mathcal L{\cal F}'(h)u=0\)。后式因为 \(u\in H\) 无零频而 \(h\) 常值。因此
\[
       |\mathcal L{\cal F}(X)-\mathcal L{\cal F}(X_*)|
          \le C V^{-1/2}\left(\sum t_p^2\right)^{1/2}\|u\|_2
          \le C r\|u\|_2 .
\]
合并 (1028) 及 \(|a+b|^2\ge|a|^2/2-|b|^2\)，置
\(D_w=H_h-E_w-C r^2 I_H\)，得
\[
         2S(e^X)\ge\langle u,D_w u\rangle
                            +\tfrac12|\mathcal L{\cal F}(X_*)|^2 .    \tag{1029}
\]

## 3　求和误差按实际权重计

\(E_w\) 范数至多 \(C\delta\)，由 \(L^2\delta\) 小可取 \(D_w\succeq H_h/2\)。有一致下端
\[
    \tfrac12\operatorname{Tr}\omega(D_w)
                      \ge F_0-C V a^2-C W r,\qquad
                     W=V+L\log(2L).                                \tag{1030}
\]
沿 \(H_h-s(E_w+C r^2 I_H)\) 对 \(s\in[0,1]\) 积分迹导数。此路径的 \(\omega'\) 按正阵序至多 \(C H_h^{-1/2}\)，由标量 \(\omega'(x)\le1/(2\sqrt x)\) 以及逆平方根的正预解式积分
\(x^{-1/2}=\pi^{-1}\int_0^\infty t^{-1/2}(t+x)^{-1}\,dt\)
得出。于是只需控制
\(\operatorname{Tr} H_h^{-1/2}(E_w+C r^2 I)\)。
在正边全坐标上把 \(H_h^{-1/2}\) 延零，其对角及 \(J_h H_h^{-1/2}J_h^*\) 的对角至多 \(C W/V\)，因为平移等变、\(\|J_h\|\le C\)，且 (1027) 给总迹至多 \(C\sum_{p\ne0}\kappa_p^{-1}\le C W\)，见 [SPECTRAL (1015)](SPECTRAL.md)。由 (1028) 的权和得迹损失至多 \(C W r\)。代入 (1027) 即得 (1030)。若直接用 \(C\delta I\) 上控 \(E_w\) 的迹费用，会多出 \(\sqrt V\)。

## 4　均值曲率给一根有正频率的常边方向

若 \(a\ge C_4 r\)，选 \(i\) 使 \(|h_i|=a\)。对任一 \(j\ne i\)，取单位李代数元 \(Y\) 使 \(|[h_i,Y]|\ge c a\)。这样的统一 \(c>0\) 由单位球紧性和李代数中心为零得到。令 \(T\in K\) 仅在全部 \(j\) 向常边取 \(Y/\sqrt V\)，故 \(\|T\|_2=1\)。取 \(\mathcal L\) 为 \(i,j\) 向面的均值测试，单位分量取 \([h_i,Y]\) 的单位化，按固定面取向选符号。定义 \(b(w)=\mathcal L{\cal F}(v_*(w)+w)\)。则
\[
             \partial_T b(w)\ge c a
                     \quad(\|w-h\|_2\le\delta).                     \tag{1031}
\]
确实 \(\mathcal L{\cal F}'(h)T=|[h_i,Y]|+O(a^2)\)，由常值群交换子
\(e^{h_i}e^{h_j}e^{-h_i}e^{-h_j}=I+[h_i,h_j]+O(a^3)\)
的导数得到，两个 \(1/\sqrt V\) 与位置和相消。又
\(\mathcal L{\cal F}'(h)D v_*(w)[T]=0\)。
两处微分相减按 (1028) 之前的局部估计和 \(V^{-1/2}\) 求和，代价至多 \(C r(1+\|Dv_*\|)\le C' r\)。将 \(a\) 的固定上端取小、\(C_4\) 取大，得 (1031)。这里只用了一个方向导数，允许四周有非交换的常边。

写 \(w=w_\perp+tT\)，在整球内的每个非空 \(t\) 截面上取 \(t_*(w_\perp)\) 使 \(|b|\) 最小。若有零点，它唯一，否则取相应端点。由 (1031)
\[
                   |b(w)|\ge c a |t-t_*(w_\perp)| .
\]
先对 \(v\) 使用 [TRANSFER (1009)–(1010)](TRANSFER.md)，(1029) 给硬块中心 \(v_*(w)\)、精度 \(D_w\) 和 (1030) 的统一费用。余下磁作用至少 \(b(w)^2/4\)。再沿 \(t\) 用同一比较，精度至少 \(c a^2\)，故额外对数损失 \(\omega(c a^2)/2\ge c' a\)。其余全部方向按高斯卷积收缩。若 \(a<C_4r\)，省去 \(t\) 比较，只需把至多 \(C r\) 记入余项。加 (1007) 得
\[
      \log\|1_{\rm chart}B_\beta 1_{\rm chart}\|
        \le -F_0-c'a+C V a^2+C(Wr+V/\beta).
\]
由 (1023) 预先令 \(V a\) 足够小，二次项可被 \(c'a/2\) 吸收。用 (1024) 及 \(W+\sqrt V\le C L^3\)，得到 (1025)。所有截面都在未投影的原边空间上，没有删除规方向的体积。
