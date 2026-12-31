# 立方空间上的中间格配分函数

本页给出稍强的有限形状公式，包括常数项。原群、固定 \(p,h,N\) 及其 \(m\) 层沿 [SUFFIX](SUFFIX.md)。可预先取 \(8\mid R_p\)，由原 AsDivisors。写 \(n=Rd_m\)，\(\epsilon=\beta_m^{-1/2}\)，\(x=x_m\sim h,\ y=2+\log b_m\)，并按 (U5) 后的结论有 \(\epsilon\sqrt h\to1\)，一致于 \(N\ge j(h)\)。

## 1　定义与结论

在辅助格 \(n^3\times T,\ T=r n\) 上只使用 \(m\) 层的显式直接面平方和行平方。无裁剪，不另作 RG。将行槽截至 \(\lceil(1+\log x)^6\rceil\)。带符号方向先重标起点再对字变方向，如 [TORUS §1](TORUS.md)。采用原系数、平均和 \(\beta_m\)，且限制
\[
                        \max_f q(U_f)\le\epsilon n^5 .
\]
此非负局部权及其积分记作 \(W_r,Z_r\)，积分用全部边的概率 Haar，未含真空标量。原方格和相应半格有
\[
 \rho_m= Z_1^{-1} W_1\,e^{o(1)}
       \ \text{在所限域上},\qquad
             \int_{\mathcal E}r_m^{(2)}=Z_{1/2} Z_1^{-1/2}\,e^{o(1)}. \tag{A1}
\]
上标 \((2)\) 表示 [WIRING (I1)](WIRING.md) 的 \(k=2\) 重复函数。两式由 [DIAGONAL §2](DIAGONAL.md) 的截断及 [SLICE (L1)](SLICE.md) 得到。第一式的域外实际概率 \(\le\exp[-c n^{10}/y]\)。

记 \(D=\dim G,\ c=c_G,\ \chi=\mathbf1_{D=3}\)，\(X=R e^{-(h-a_p)/c}\)，定义
\[
 \begin{split}
 B(X)&=1+\log(1/X),\\
 F(r)&=2\sum_{j\in\mathbb Z^3\setminus\{0\}}
                    -\log(1-e^{-2\pi r|j|}),\\
 I_D&=\lim_{\epsilon\downarrow0}
    \frac{\int_{|Y|\le1}\exp[-C(Y)^2/(2\epsilon^2)]\,dY}
         {\epsilon^{2D}(\log(1/\epsilon))^\chi},\qquad
 C(Y)^2=\sum_{i<j}|[Y_i,Y_j]|^2,\quad Y\in\mathfrak g^4,\\
 \Xi_G&=\frac{\#\{g\in(\ker\operatorname{Ad})^4:
                         g_i g_j=g_j g_i\ \forall i,j\}}
                     {\operatorname{vol}G},\\
 L(X)&=\tfrac D2\log B(X)+\chi\log(1+\log B(X))
       +\log\!\left[(2\pi)^{-3D/2} c^{D/2}\,2^{-\chi}\Xi_G I_D\right].
 \end{split}                                                       \tag{A2}
\]
颜色、体积与 Lie 括号均用 [HOLONOMY §1](HOLONOMY.md) 的规范，\(\operatorname{vol}G\) 是未归一的不变 Riemann 体积，等于 \(1/j_0\)。\(\ker\operatorname{Ad}\) 有限，由紧性及 Lie 中心为零。\(I_D\) 依赖具体 Lie 代数和度量。以下有不依赖 \(r\) 的一个数 \(B_n^*\)，允许依赖本层数据，使对每个固定 \(r>0\) 且 \(rn\) 整数，
\[
 \boxed{\quad
      \log Z_r=r B_n^*+ L(X)-\tfrac{3D}2\log r+D F(r)+o(1).
      \quad}                                                       \tag{A3}
\]
还需一个单侧版本。取正整数
\(r_h=\lceil(\log h)^2\rceil\)，则
\[
                        \log Z_{r_h}\le r_h B_n^*+o(r_h).          \tag{A4}
\]
本页不把辅助 \(Z_r\) 当作真实短矩形的配分函数。回到原格的步骤见 [MOMENTS](MOMENTS.md)。

## 2　四个谐分量的常数

当 \(D>3\)，将 \(Y=\sqrt\epsilon\,Y'\) 代入。由 [VOLUME §2](VOLUME.md) 的单位环带幂 \(2D+1/2\)，大半径 \(R'\) 的二进环带上无量纲积分至多 \(C/R'\)，按指数壳求和同该文第 3 节。故 \(I_D\) 为全欧氏空间的收敛积分，严格正。

当 \(D=3\)，取正交颜色基，令 \(\lambda=|[e_1,e_2]|>0\)。括号为 \(\lambda\) 倍向量积，允许反定向。单位球面 \(S^{11}\) 上的交换四元组为
\((v a_i)_i,\ v\in S^2,\ a\in S^3\)，同时取负相同。此嵌入子流形的体积为 \(4\pi^3\)，因为导数在两个切空间的正交和上等距，参数化恰有两重。法向空间为 \(v^\perp\otimes a^\perp\)，维数六。六个括号的联合微分在法空间上为 \(\lambda\) 倍等距映射到其像。可将 \(v,a\) 分别旋到首个坐标轴来核算。故对 \(\eta\downarrow0\)，球面上的指数积分为
\[
     \int_{S^{11}} e^{-C(Y)^2/(2\eta^2)}\,d\sigma
       =(4\pi^3)(2\pi)^3\lambda^{-6}\eta^6(1+o(1)).
\]
在紧子流形的法向图中缩放法坐标，用固定高斯上端作支配即可，图外指数小。径向积分中取 \(\eta=\epsilon/\rho^2\)，\(\rho\le\sqrt\epsilon\) 的部分为 \(O(\epsilon^6)\)。外段主积分是 \(\epsilon^6\int_{\sqrt\epsilon}^1d\rho/\rho\)，取对数平均后
\[
                         I_3=16\pi^6\lambda^{-6}.
\]
这也说明积分域从单位球换为包含原点邻域的任一固定有界邻域均不影响 \(I_D\)。

## 3　矩形的主图

先固定 \(r\)。将 [SLICE (L2)](SLICE.md) 的 \(n_i\) 取为 \(n,n,n,T\)，体积 \(V=\prod_i n_i=r n^4\)，背景改为
\(B_i(Y)=\exp(Y_i/n_i)g_i^{\mathbf1_{\mathrm{wrap}}}\)。
图的存在、唯一到 \(K\)、逆阵界及指数展开完全按 SLICE §1–4。具体所需修改为下列各项。

* 树路和周期矩形最多损失固定的 \(r\) 常数。保留的底扭转模仍有频率下端 \(c_{g,r}/n\)。选足够小的图半径使扰动吸收成立。谐边微分为各方向 \((\sqrt V/n_i)(I+O(\delta/n_i))\)。若 \(k=\dim K\)，(L3) 的幂因子为
\(\prod_i(\sqrt V/n_i)^k V^{-k/2}=V^{k/2}\)。
* 由 (L5) 的同一证明，精确背景能量
\[
 U_0(Y)=(1+o(1)) C_r(Y)^2,\qquad
 C_r(Y)^2=\sum_{i<j}\frac{V}{n_i^2n_j^2}|[Y_i,Y_j]|^2 .
\]
令 \(Y_i=n_i V^{-1/4}Y_i'\) 则 \(C_r(Y)=C(Y')\)，Jacobian 为一。带 \(o(1)\) 的系数仅用于夹在两种高斯宽度之间，未把它在整个域乘到 \(C_r^2/\epsilon^2\) 后称为一致小量。截断行与原行的差在这些图上给逐场指数误差 \(o(1)\)，故行列式仍用原 \(M\)。
* (L6) 不变。依 SLICE §4 把 \(f\) 减去 \(2\log n\) 后在半径 \(C_r/n\) 截断。所有格距都可比，最短格倍频 \(\gtrsim_r n\)，故每个剔除模仍给 \(-2\log n+O_r(1)\)，其余误差 \(O_r(1)\)。这给 (L7) 的固定形状形式。\(V^{k/2}\) 对应 \(n^{2k}\) 仅差常数。

由 [VOLUME §3](VOLUME.md) 和 [BOSON §1](BOSON.md)，\(k<D\) 的各图在总量中占 \(o(1)\)。\(k=D\) 的主图可各取一个共轭轨道代表，其邻域互不相交。主图在归一质量下对每个固定 \(C'\) 有 \(n^{C'}|Y|\to0\) 依概率成立，因第 2 节的尾估计也用于变换后的固定半径域。故 \(J_Y/\sqrt{\det K_Y}\) 可在主项中换成 \(J_0/\sqrt{\det K_0}\)，相对误差 \(1+o(1)\)。在 \(|Y|\le n^{-C'}\) 上用逆阵、维数、字长矩的多项式界，指数 \(C'\) 取充分大。其余部分用定形 (L7) 的比值上界。主图上 \(K_0\) 是无扭转的实算子，且 (L6) 在零背景精确成立。

还要核对矩形限制事件不会截去主积分。给定 \(Y\) 且 \(C_r(Y)\le\epsilon n\)，横向高斯的二阶矩满足
\(\mathbb E\|d_Y Z_{\rm edge}\|^2\le C\epsilon^2 n^4 y^C\)，由 \(M_Y\ge y^{-C}I\)。故 \(\|d_Y Z_{\rm edge}\|\le\epsilon n^3\) 及 \(\|Z_{\rm edge}\|\le\epsilon n^b\) 的概率趋一，固定 \(b\) 可取足够大。由 (L5) 前的面展开，此域的全部面 \(q\le\epsilon n^5\)。更大的 \(C_r\) 是可忽略的指数尾。上界用全图的未限制积分。故上述主项相对误差确为 \(1+o(1)\)。

各主图的 \(1/\operatorname{vol}K\) 之和为 \(\Xi_G\)，因为此时 \(K\) 在 \(G\) 中有有限指数，指数即轨道点数。合并 Haar 和高斯积分得
\[
 \begin{split}
 \log Z_r={}& V\,[3\log j_0+(3D/2)\log(2\pi\epsilon^2)]
        +(D/2)\log V+D \Sigma_{n,T}^0(f)\\
       &+\log\!\big[(2\pi)^{-3D/2}\Xi_G
                    \epsilon^{-D}(\log(1/\epsilon))^\chi I_D\big]+o(1).
 \end{split}                                                        \tag{A5}
\]
这里 \(\Sigma\) 沿 [TORUS](TORUS.md) 的定义，每色仅去掉一个频率。末行的对数即 \(L(X)+o(1)\)，因为 \(h=a_p+c\log(R/X)\)，\(\epsilon\sqrt h\to1\)。

## 4　零扭角和体积项

沿 [TORUS §2–3](TORUS.md)，设 \(\omega(p)=2\operatorname{arsinh}(\sqrt{\Delta_s(p)}/2)\)，
\[
 C_n=n\left(\sum_{j\in(\mathbb Z/n)^3}\omega(2\pi j/n)
                              -n^3\int\omega\right).
\]
不用知道 \(C_n\) 的极限。零扭角时间乘积在 \(j=0\) 去掉零模后恰为 \(T^2\)，因 \(\prod_{l=1}^{T-1}|1-e^{2\pi\mathrm i l/T}|=T\)。其余热和按 \(\omega(p)\ge c'|p|_{\mathbb T^3}\) 支配收敛，故
\[
 \Sigma_{n,T}^0(f)=V\int f -2\log T-r C_n+F(r)+o(1).
\]
余符号的格和误差为 \(O_r(y^C\log n/n)\)，由 (I8)。因此令
\[
 B_n^*=n^4\left(3\log j_0+(3D/2)\log(2\pi\epsilon^2)+D\int f\right)-D C_n .
\]
在 (A5) 中 \( (D/2)\log V-2D\log T=-(3D/2)\log r\)，即得 (A3)。

## 5　长辅助格的单侧估计

现在取 \(r=r_h\)。不调用固定形状的图估计。按 [TORUS §1](TORUS.md) 和 [DET](DET.md) 的树规上界，在最大边长 \(T\) 下所有树逆阵、秩误差仍为固定多项式及 \(O(\log(Ty))\)。由于 \(T\) 仅为 \(\log h\) 的固定次幂，面展开与 Haar 误差仍为 \(o(1)\)。记 \(c_0=\log j_0+(D/2)\log(2\pi\epsilon^2)\)，有
\[
          \log Z_r\le(3V-3)c_0+D\sup_{\theta}\Sigma_{n,T}^{\theta}(f)
                             +O(\log(Ty)).
\]
余符号 \(f+\log\Delta\) 在半径 \(O(1/n)\) 截断，所改模数 \(O(r)\)，每项 \(O(y^C/n)\)，格倍频下端 \(n\)，给误差 \(O(r y^C(1+\log n)/n)=o(r)\)。

对 \(-\log\Delta\) 用时间乘积。\(j=0\) 单项去掉 \(l=0\) 后仍有
\[
 -\log\frac{\cosh(T\omega(p_0))-\cos\theta_4}
             {\cosh\omega(p_0)-\cos(\theta_4/T)}
                         \le -T\omega(p_0)+O(1)
\]
一致成立。若 \(T\omega\le1\) 由商 \(\asymp T^2\)，否则由分子 \(\gtrsim e^{T\omega}\)、分母有界。其余热和 \(\le Ce^{-c'r}\)，由 \(T\omega(p_j)\gtrsim r|j|\) 得到。真空项还有
\[
           \sum_j \omega((2\pi j+\theta_s)/n)
                       \ge\sum_j\omega(2\pi j/n).
\]
确实，作为 \(u=\Delta_s\) 的函数，\(\omega(0)=0,\ \omega'(u)=[u(u+4)]^{-1/2}\)。后者由两次 Gamma 积分为正指数混合，故 \(\omega(u)\) 为 \(1-e^{-tu}\) 的正混合。每个 \(e^{-t\Delta_s}\) 的 Fourier 系数均非负，直接展开各方向的 \(\exp(t e^{\mathrm i p_i}+t e^{-\mathrm i p_i})\)。对格求和后零扭角给最大，积分得所需方向。这保持了 \(r C_n\) 的精确系数。综上，
\[
          \sup_\theta \Sigma_{n,T}^{\theta}(f)
                               \le V\int f-r C_n+o(r).
\]
因 \(|c_0|=O(\log h)=o(r)\)，证明 (A4)。
