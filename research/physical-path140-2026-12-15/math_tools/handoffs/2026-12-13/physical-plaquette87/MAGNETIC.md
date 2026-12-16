# 只给两种空间面加源，定量丢掉边界变量

沿用 [ELECTRIC](ELECTRIC.md) 的 \(Z_n,Z_{kn},V=L^3,D_k\)。另一种选择是直接在一张空间片内用**实际基本面矩阵**作读数。每条读数都在一个固定的开链规变标架中。格上在这张片及长圆上每隔 \(n\) 步的同类片施加实线性源。背景面价仍用原来的 \(\beta\)。末端误差下有显式估计，统一于全部整数 \(k\ge2\)。凡涉及面矩阵，均含原表示的全部实分量。

## 1　对任意一片上的读数作正积分

普通正半定核 \(T^n(x,y)\) 连续且逐点严格正。可取实 Hilbert 空间中的连续向量 \(v_x\)，满足
\[
   \langle v_x,v_y\rangle=T^n(x,y),\qquad
    \psi_x=v_x/\|v_x\|,\qquad
    dP(x)=\frac{T^n(x,x)}{Z_n}\,dx.
\]
例如直接按上述内积对形式向量取商、完备化。点值矩阵半正定可由小邻域的归一指示函数逼近。\(P\) 是原短圆一片的边缘。整片顶点规变不改变 \(v_x\)，因为两端各有 Gauss 投影。

取一组有限有界的实向量 \(f_e(x)\)，合记 \(f(x)\)，标签 \(e\) 以后取为基本面。对 \(0\le u<\infty\) 和向量源 \(\xi\)，置
\[
 A=\int |v_x\rangle\langle v_x| e^{\xi\cdot f(x)-u|f(x)|^2/2}\,dx,
 \quad Z=\operatorname{Tr}A,\quad H=\operatorname{Tr}A^k,\quad
 g=H^{1/k},\quad F_k(u)=\int g\,d\gamma_u.                         \tag{10}
\]
按内积展开，\(H\) 是长圆在 \(k\) 张指定片上放同一组源的真实积分，\(Z\) 是短圆在一张片上放源的积分。没有取带源热迹的非整数传播时间。按 [ELECTRIC (3)](ELECTRIC.md) 定义 \(C_{e,\ell},C\)，将读数 \(W_e\) 换成 \(f_e\) 即可。所有 \(\ell\) 上仍逐分量非负。若 \(|f_e|=1\)，有 \(C_{e,\ell}\le1\)。

对任意 \(S>0\)，(4)、(8) 现在给
\[
 \begin{split}
  0\le B_k(S)&:=\tfrac12\int_0^S E_{\nu_u} C\,du
          =\log F_k(S)-k^{-1}\log Z_{kn}\le D_k,\\
  D_k&=B_k(S)+R_k(S),\qquad R_k(S)=\log\frac{Z_n}{F_k(S)},\\
  D_k&=\tfrac12\int_0^S E_{\mu_u}[C-|z-m|^2]\,du+\bar R_k(S),
       \qquad \bar R_k(S)=E_{\mu_S}\log\frac Zg .
 \end{split}                                                      \tag{11}
\]
概率仍为 \(\nu_u=\gamma_u g/F_k(u)\) 和 \(\mu_u=\gamma_u Z/Z_n\)，其中 \(\mu_u\) 可从 \(X\sim P\) 及独立 \(G\sim\gamma_1\) 以 \(\xi=uf(X)+\sqrt u\,G\) 得到。按迹范数和 Jensen，
\(0\le R_k(S)\le\bar R_k(S)\)。
取 \(S\to\infty\) 前不将任何剩余项置零。

## 2　沿第一空间轴每 \(m\) 格重新选标架

固定 \(2\le m\le L\)。把每条第一轴长 \(L\) 的圆按同一次序切成 \(b=\lceil L/m\rceil\) 个线段，每段有至多 \(m\) 个顶点。段内的第一轴正边构成森林，在各段起点用单位规变，逐根边把森林边变成单位。其余边按同一顶点规变改写，得到 \(x^*\)。此操作对每片单独作，且 \(v_{x^*}=v_x\)。

记 \(\mathcal P\) 为每根森林边起始的 \(12,13\) 两种空间基本面，\(f_e(x)\) 为 \(x^*\) 中该面绕行矩阵按实部虚部展开后除以 \(\sqrt r\)。沿正方向 \(1,j,-1,-j\) 走，
\[
      U^*_{1j}(i,y,z)=x^*_j(i+1,y,z)\,x^*_j(i,y,z)^{-1}
                         \qquad(j=2,3).                           \tag{12}
\]
因此给定 \(\mathcal P\) 中全部矩阵，另给每段起点的两根横边与每段末端的一根跨段边，共 \(3bL^2\) 个群元，便能恢复整张 \(x^*\)。这里的 \(i\) 是第一坐标，段的划分不依赖 \(y,z\)，故横边可以绕行。在原坐标中 \(f_e\) 是沿各段开链平行搬运后的面矩阵，用到的只有同片原边。若在各指定片作森林规变，源是对原面矩阵的实线性读数。使用同一个源时每片按同一处方处理。

**测量限制。** (12) 依赖完整矩阵的乘法，只有 \(\Re\operatorname{Tr} U_e\) 不能这样恢复。这里也没有把一项原面矩阵等同于不加搬运的另外一项。

## 3　剩余项的尺寸和噪声都可显式支付

对所有 \(0<\eta\le1,\ S>0\)，有只依赖原嵌入的常数使
\[
 \boxed{\qquad
   0\le R_k(S)\le\bar R_k(S)
       \le C_G V\left[\frac{\log(2/\eta)}m+
                      \beta\left(\eta+\frac m{\sqrt S}\right)\right].
       \qquad}                                                    \tag{13}
\]
证明先比较给定两片的向量。记 \(q(g,h)=\|g-h\|_{\rm Frob}/\sqrt r\)。在 \(T^n(x,y)\) 中改变一个端片 \(x\) 的空间边，每根边影响有界个半权空间面和一层时间面。由弦距的左右不变性和归一迹的 Lipschitz 界，逐场对数变化至多
\(C\beta\sum_{e\in\mathcal E}q(x_e,x'_e)\)。
固定其余积分，比较后再积分保持此界。对 \(T^n(x,y)\) 和两条对角值取比，利用各自规变，得
\[
 \langle\psi_x,\psi_y\rangle^2
     \ge \exp\left\{-C\beta\sum_{e\in\mathcal E}
                                q(x^*_e,y^*_e)\right\}.            \tag{14}
\]
这不需端片处的密度下端与体积无关。

将第 2 节的 \(3bL^2\) 个额外群元分别按弦距直径 \(\eta\) 分箱。紧矩阵群放在有界实欧氏盒内即可做到总箱数
\(M\le\exp[C_G V\log(2/\eta)/m]\)，因 \(b\le2L/m\)。在同一个联合箱的两片上，由 (12) 逐格比较得
\[
      \sum_{e\in\mathcal E}q(x^*_e,y^*_e)
          \le C V\eta+m\sum_{e\in\mathcal P}|f_e(x)-f_e(y)|.      \tag{15}
\]
每个起点误差在一段内传播一次，每个面误差只影响该段的后续横边。

给定末端的 \(\xi\)，令 \(\rho=A/Z\)，其谱是概率列。因此
\[
 \frac{g}{Z}\ge\|\rho\|_{\rm op}\ge\operatorname{Tr}\rho^2
        = E\big[\langle\psi_X,\psi_Y\rangle^2\mid\xi\big],
\]
其中给定 \(\xi\) 两片按 (10) 的真后验独立。令箱概率为 \(p_j\)。取同箱项，在各箱内按 (14)、(15) 和 Jensen 得
\[
 \operatorname{Tr}\rho^2\ge
 \sum_{j:p_j>0}p_j^2
   \exp\left[-C\beta V\eta-C\beta m
         \sum_{e\in\mathcal P}
               E\big[|f_e(X)-\xi_e/S|\mid\xi,j\big]\right].
\]
第二次以 \(p_j\) 作 Jensen 权，得到 \(\log(Z/g)\) 至多是箱熵 \(\log M\) 的上端加指数中的平均费用。对 \(\mu_S\) 平均后，每个测量误差的均值恰为 \(E|G_e|/\sqrt S\)，故得 (13)。尤其不能对很小的 \(p_j\) 先各付一次 \(-\log p_j\) 再无权相加。

## 4　只需多项式大小的辅助量

取
\[
       L=n^6,\qquad k=n^5,\qquad m=n^5,\quad
                   \eta=n^{-5},\qquad S=n^{20}.                  \tag{16}
\]
由 (11)、(13) 得
\[
 0\le n^4(P_{n,L}-P_{L,L})
       -\frac{n^3}{2V}\int_0^{n^{20}} E_{\nu_u} C\,du
             \le \frac{C_G(1+\beta+\log n)}{n^2}.                 \tag{17}
\]
把 \(\nu_u,C\) 换成 \(\mu_u,C-|z-m_{\rm av}|^2\) 时同样成立，此处 \(m_{\rm av}\) 是长圆条件均值，和分段长度 \(m\) 区分。若只求压强上端，后一式可删掉负平方。两种版本的额外测量量都为零或实正概率下的期望。

参数 \(m,S\) 只出现在本页的剩余费用。若为较窄盒选别的 \(m\le L\)，可直接按 (13) 记账。也可在切断前的所有第一轴圆取 \(m=L\)，此时边界变量只有 \(3L^2\) 个。第 4 节各式并未把网格或源积分声称为多项式时间算法。积分维数、稀有场和条件长圆的计算仍可能很难。
