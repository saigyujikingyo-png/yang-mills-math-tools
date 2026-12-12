# 双片联合散度与两套平方

## 1　原来的概率空间

在普通周期 Wilson 原场上，以 \(e^{-\beta S}\) 乘概率 Haar。基本 \(SU(2)\) 的链变量是单位四元数，\(S=\sum_p(1-\operatorname{Re}U_p)\)。每张几何面只计一次。时间圆上两截面向两侧各走一步，形成 \(X_0,\ldots,X_n\)。每一 \(X_j\) 包含该时刻的两张完整空间片。各层不重合，层间只有相邻项有关联电面，两条缝间留出足够空弧。要求任一内层的四张相邻片互异。下文的电作用按真实时间键把同一条空间边的两个端值放到同一环境欧氏空间中比较。

原源 \(U\) 有界且支撑在最内侧，\(f_j=E[U\mid X_j]\)。允许有限列复源。以下的平方均为原场二范数平方，可以逐方向取值。记

\[
 d_j=f_j-f_{j-1},\qquad \mathcal D=\sum_{j=1}^n\|d_j\|^2
       =\|f_0\|^2-\|f_n\|^2,\qquad D_j=\beta^{-1/2}\nabla_{X_j}.
\]

给定 \(X_j\) 后内、外弧独立，内层 \(i<j\) 有 \(E[f_i\mid X_j]=f_j\)。用外弧的递减信息做塔式条件期望，\(d_j\) 两两正交。计算不要求两臂等长。保留真时间键或作同时换框并在边缘投影，不能独立改变一侧的规范。若使用原两片的物理布局，可取时刻 \((-ja,R/2-4+ja)\)，\(n=2/a\) 为整数。末端在 \((-2,R/2-2)\)，初端与 \((0,R/2)\) 不同。比较原 \(Q_0\) 必须另取其指定反射，不能替换 \(\|f_0\|^2\)。

设 \(V_j\) 是只读 \(X_j\) 的切向量场，\(V_0=V_n=0\)。先光滑后按图范数闭包。联合散度

\[
 J_j V_j=-\beta^{-1/2}\operatorname{div} V_j+
             \sqrt\beta\,\langle \nabla_{X_j} S,V_j\rangle
\]

取值于完整原场。下文内积的交叉项一律取实部，复化切场用 Hermitian 范数。分部积分给

\[
 \langle f_i,J_jV_j\rangle=\mathbf1_{i=j}\langle D_j f_j,V_j\rangle,\quad
 \langle J_{j-1}V_{j-1},J_j V_j\rangle
      =-E\langle V_{j-1},V_j\rangle_{\rm tr}.                         \tag{1}
\]

第二式中对另一层的导数只能落在混合电面 Hessian 上。不同边不混合，非相邻层为零。下标 tr 表示用原时间键搬运后在环境空间作内积。不可先把一端投影后再用投影后的范数支付两端。若切场读了另一层，式 (1) 一般会多出项。

## 2　高斯分解与有符号移项

第 \(j\) 缝的内、外双片记 \(X,Y\)。取正数 \(c\)，
\(G_c=\sqrt\beta(cX+c^{-1}Y)+\xi\)，噪声为独立标准实高斯。与原电面相乘后，混合指数 \(\beta X\cdot Y\) 正好消去，单端平方为常数。按两臂的换框和规范平均，给定 \(G_c\) 内外条件独立。取

\[
 H_j^c=E[f_{j-1}\mid G_c],\quad h_j^c=E_\xi H_j^c,\quad
 w_j^c=E_\xi[\xi H_j^c],\quad r_j^c=2h_j^c-f_{j-1}-f_j.
\]

记 \(\mathcal H_c=\sum_j(E\operatorname{Var}_\xi H_j^c-\|w_j^c\|^2)\)，包括全部二阶及以上的 Hermite 成本。内外条件独立给 \(E[h_j^c\mid X_j]=f_j\) 与 \(\langle h_j^c,f_{j-1}\rangle=\|H_j^c\|^2\)。从而 \(E[r_j^c\mid X_j]=0\)，不同 \(r_j^c\) 正交，展开平方得

\[
 \mathcal D=\|\sum r_j^c\|^2+4\sum\|w_j^c\|^2+4\mathcal H_c .         \tag{2}
\]

在同一缝内令 \(P_j^c=c V_{j-1}+c^{-1}V_j\)，\(J_\Sigma=\sum J_j V_j\)，\(A=\sum\operatorname{Re}\langle D_j f_j,V_j\rangle\)，\(B=\sum\|J_jV_j\|^2\)，\(N=\sum\|V_j\|^2\)。高斯微分给 \(D_Xh=c\Pi_X w,\ D_Yh=c^{-1}\Pi_Yw\)。只有缝两端的联合散度与 \(r_j^c\) 有配对。每个内层在两个相邻的 \(r\) 中各出现一次。因此

\[
 \operatorname{Re}\langle \sum r_j^c,J_\Sigma\rangle
        =2\sum\operatorname{Re}\langle w_j^c,P_j^c\rangle-2A,\qquad
 \|J_\Sigma\|^2+\sum\|P_j^c\|^2=B+(c^2+c^{-2})N.                     \tag{3}
\]

令 \(E(V)=\mathcal D-8A+4B+8N\)。由 (2)–(3) 直接配方得到主控所给恒等式的任意试场版

\[
 E(V)+4(c-c^{-1})^2N
  =4\mathcal H_c+4\sum\|w_j^c-P_j^c\|^2+\|\sum r_j^c+2J_\Sigma\|^2 . \tag{4}
\]

若每缝单独选 \(c_j\)，左边的补偿改为
\(4\sum_{1\le j<n}(c_j^{-2}+c_{j+1}^2-2)\|V_j\|^2\)，可有负号。下文默认 \(c=1\)，省略该上标。

## 3　互补的另一套平方

令 \(J_{\rm alt}=\sum_{j=1}^{n-1}(-1)^jJ_jV_j\)，
\(L=\sum_{j=1}^n(-1)^j d_j\)。由 (1) 和不同 \(d_j\) 正交，

\[
 \|L\|^2=\mathcal D,\quad \operatorname{Re}\langle L,J_{\rm alt}\rangle=2A,
 \quad \|J_{\rm alt}\|^2=B+2N-\sum_j\|V_{j-1}-V_j\|^2.
\]

最后一项和下文所有相邻向量都包含真实搬运。于是

\[
 \boxed{\ E(V)=\|L-2J_{\rm alt}\|^2+4\sum_j\|V_{j-1}-V_j\|^2.\ }      \tag{5}
\]

首尾对零场的两项不能省。对 \(T_j=J_j^*J_j+2I=:B_j^\circ\) 和 \(V_j=T_j^{-1}D_j f_j\)，
\(E(V)=\mathcal D-4R,\ R=\sum_j\langle D_j f_j,T_j^{-1}D_j f_j\rangle\)。若使用更大正形式 \(T_j\)，则 \(E(V)=\mathcal D-4R-4\sum_j\langle V_j,(T_j-B_j^\circ)V_j\rangle\)。两套都是同一份费用，不能相加后还只付一份。

特别地 \(4\sum R_j(B_j^\circ)\preceq A_0-A_n\)，其中 \(A_j=f_j^*f_j\)。也可以直接编译一组试场。取 \(C\) 为各试场交替散度的完整 Gram，\(Y\) 为试场与 \(Df\) 的配对矩阵。沿任意试场表有 \(4Y^*C^\dagger Y\preceq A_0-A_n\)，同时 \(\ker C\subset\ker Y^*\)。这是把 \(L\) 投影的 Schur 不等式。零空间包括时间系数恰好抵消的方向。

## 4　平滑算子与有限截断

球面上加权分部积分并交换协变导数。单位 \(S^3\) 的 Ricci 为 \(2I\)。用真实 \(X_j\) 边缘的联络伴随，得

\[
 B'_j=(4+2/\beta)I+\nabla^2 M_{\rm sp}+\beta^{-1}\nabla^*\nabla ,
 \qquad
 \langle V,(B'_j-B_j^\circ)V\rangle
   =\beta^{-1}\|dV^\flat\|^2+
     E\langle V,(2I-\nabla_{X_j}^2 S_{\rm el})V\rangle\ge0 .         \tag{6}
\]

这里 \(dV^\flat\) 按 \(i<k\) 的外形式求范数。为核对系数，联合散度平方的导数项为
\(\beta^{-1}\sum_{i,k}\langle\nabla_iV_k,\nabla_kV_i\rangle\)，与联络梯度平方之差是上面的外微分项。每个相邻电面在这一端只有一条变量边，切向 Hessian 的特征值为该面半迹，故上下端各一。空间面沿四边独立测地线的二阶绝对值不超过四个速率之和的平方，每根边有四个空间面。因此 \(J_j^*J_j\preceq(18+2/\beta)I+\beta^{-1}\nabla^*\nabla\)。常数 18 用于单层，另付两端时应为 20。

固定有限格可对所有式子作源表极化。若诉诸相同的 Hermite 截断，必须保留 \(\mathcal H\) 中未显式计算的非负尾，或只把已计算的部分用于下界。单独计算 \(w\) 不能判定 \(H\) 是否保留高阶信息。
