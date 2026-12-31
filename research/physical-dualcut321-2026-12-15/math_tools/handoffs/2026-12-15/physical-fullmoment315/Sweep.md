# 在固定短边区间内，先取所有可比长边的上确界

2026-12-31。同一层记平台为 \(h=h_n\)，\(L=\log h\to\infty\)。记 \(I\Subset(0,\infty)\) 为预定的闭区间，旁观短边 \(y,z\) 也在预定正紧段。用 \(x\in I\) 作热时间，\(Y\) 是长空间边。置
\[
 \mathcal M(Y,x)=\frac{\sum_i k_i^2e^{x\mu_i(Y)}}{Z(Y,x)},\qquad
 Z(Y,x)=\sum_i e^{x\mu_i(Y)}
       =\sum_i e^{Y\lambda_i(x)},\qquad A(x)=\max_i\lambda_i(x).
\]
所有式子保留 \(y,z\)，不把不同形状的根按编号配对。采用[本轮同史前件](Moment.md)，包括 [A277.2](../physical-peakrelay277/README.md)、[#313 O1](../physical-plateau313/Odd.md)、[#314 B1–7](../physical-farangle314/Angle.md)、[C1–5](../physical-farangle314/Cut.md) 和 [P2](Tilt.md)。不要求下穿符号、首根单重、有限层间隙下端或另测半时压强。

**结论。** 任取固定 \(0<c<C<\infty\)。可用仅含普通无缝迹的一张非负函数 \(R_L(x)\)，使
\[
 \boxed{\quad
   \sup_{cL\le Y\le CL}\mathcal M(Y,x)\le C_1 L^4 R_L(x),
 \qquad \int_I R_L(x)\,dx\le C_1 L .\quad}                       \tag{W1}
\]
常数对 \(y,z\) 一致。于是对实长度的 Lebesgue 测度，
\[
 \left|\left\{x\in I:\sup_{cL\le Y\le CL}\mathcal M(Y,x)
                                      \ge D L^{5}\right\}\right|
          \le C_2/D .                                             \tag{W2}
\]
特别是任何固定正比例的六次幂饱和只能出现在总长 \(O(1/L)\) 的短边集合。\(Y\) 可以按当前层和三个短边选取。由 [#314 B1](../physical-farangle314/Angle.md) 和 [C5](../physical-farangle314/Cut.md)，(W1) 在任一固定 \(0<p<2\) 的矩上可直接换为逐点 \(O_p(L^{3p/2})\)。

还有**同盒三向**版。在任一预定短边立方体 \(I^3\) 上，依次以三个坐标作时间，另外两坐标作旁观边。除体积 \(O(1/D)\) 的集合外，同一短边三元组在三种读法中同时有 W2 对应的上端。若另有 \(A(x,y,z)\in[\alpha_0,\alpha_1]\Subset(0,\infty)\)，则真实普通峰 \(Z(T(x,y,z);x,y,z)=2h\) 存在唯一 \(T>1\)，且 \(T A=L+O(1)\)。因此只须 \(c<1/\alpha_1,\ C>1/\alpha_0\)。上述估计也覆盖这些峰和它们的固定相对邻域，适当调宽 \(c,C\) 即可。取 [A277.9](../physical-peakrelay277/README.md) 一只原峰且先固定 \(m\)，在 \((1,1,1)\) 附近有一只只依赖 \(m\) 的正宽实盒可用。这里的 \(L\) 与该峰 \(\log X\) 只差 \(O(1/X)\)。存在性使用 [H11](../physical-peakturn302/Bands.md) 的有限根截断，\(Z(1)=h+O(1)\)，\(Z\) 沿长边凸，首指数有正下端。三向结论由 W1 对各轴积分取并集，**不**从三个独立挑出的好集合抽同一点。

## 1　普通三迹差控制全部实节点

下文允许 \(cL/2\le Y\le 2CL\)，所有常数可依赖这个预定区间的倍率。写 \(M=Z\mathcal M,\ \ell=\log Z\)。首先在任一整数比 \(Y=jx\) 证明
\[
 \mathcal M(Y,x)\le C_3 L^4\left(L^6 e^{Y A(x)}/Z(Y,x)
                                                      +e^{-\epsilon L}\right).
                                                                    \tag{W3}
\]
这个较宽的幂只用在远离峰头的一端，\(\epsilon>0\) 与形状无关。

实际用到的去平台界为
\[
 |Z(Y,x)-h|\le C L^2e^{Y A(x)}.                                   \tag{W4}
\]
见 [R4](../physical-plateau313/Right.md)。\(A\) 在稍宽段非负、逐变量凸、有统一 Lipschitz 界。故在 \(Y\) 移动有界距离、\(x\) 移动 \(O(1/L)\) 时右端只改变有界倍率。分别沿两轴取中心二差，用 \(2(\cosh t-1)\ge t^2\) 和正谱，得
\[
 Z_{xx}\le C L^4e^{YA},\qquad Z_{YY}\le C L^2e^{YA}.
\]
一阶用凸割线，混合导用 [P5 后的两变量论证](Tilt.md)，在缩放坐标 \((Y'-Y,L(x'-x))\) 先逐轴复化二阶导，模由实部控制，竖向积两次再用双变量 Chebyshev 和 Cauchy，故 \(|Z_{xY}|\le C L^3 e^{YA}\)。从而在 [G2](Profile.md) 中，普通导数各项的和由 \(CL^4 e^{YA}/Z\) 上控。用到 \(Z\ge e^{YA}\) 及普通对数一阶割线 \(|\ell_x|\le CL,\ |\ell_Y|\le C\)。

为处理 G2 中的 \(D_Y\)，用 [B2–4](../physical-farangle314/Angle.md) 的 \(q=j+\delta,\ c'=Y/\sqrt{q^2-\delta^2},\ S=c'q\)，\(0<\delta<1/8\)，原普通分母 \(Z_0=Z(S,c')\asymp Z(Y,x)\)。只看
\(f(w)=F_q(w)-h/Z_0\)。B5 允许如此扣常数，因为 \(Z_0\ge h-O(L)\)。对实节点 \(w=r+\delta,\ |r|\le\rho L\)，普通矩形两边为
\[
        R_r=Y+O(1+r^2/L),\qquad s_r=x+O(1/L+r^2/L^2).
\]
其带缝值与普通无缝值之差，至多为该长向非零动量总热权的两倍。在 O1 取系数一，整数步数参数 \(\lceil L\rceil\)，故右侧只读热时间 \(s_r,s_r+s_r/(2\lceil L\rceil),s_r+s_r/\lceil L\rceil\) 的二差并乘 \(O(L^4)\)。在这三个点按 W4 消去常数 \(h\)。于是
\[
  |f(r+\delta)|\le C L^6 e^{Y A(x)+C r^2/L}/Z_0 .                  \tag{W5}
\]
这里不用 [E1](../physical-plateau313/Exponential.md) 中中心平台的指数精度，也不用把那里的真零根传给另一张旁观截面。

对 \(f(w)e^{-D w^2/L}\operatorname{sinc}(w/16)^8\) 用 [B12 的同一矩形](../physical-farangle314/Angle.md)。固定 \(D\) 足够大再定矩形倍率足够小。节点项按 W5 绝对求和，围道按 B5 付 \(O(e^{-\epsilon L})\)，这一项单独保留。对 \(|w|\le1\) 除掉阻尼并用 Cauchy，给
\[
 D_Y\le C L^6 e^{Y A(x)}/Z(Y,x)+C e^{-\epsilon L}.
\]
与 G2 及 N12 的指数误差合并即为 W3。每次固定形状和整数 \(j\) 再让 \(\delta\downarrow0\)。

## 2　一张去平台热迹支付所有长边的内部方差

取 \(a_0=1/(4C)\)，预定 \(Y_0=cL/4\)。在 \(A(x)\ge a_0/2\) 上设
\[
    G(x)=\log[Z(Y_0,x)-h].
\]
在此区域对充分晚的层有
\[
 |G'|\le C_4 L,\qquad G''\ge-C_4 L,\qquad
 \ell_{xx}(V,x)\le C_4(L+|G''(x)|)
    \quad\left(
       cL/2\le V\le2CL,\ V A(x)\ge L+3\log L
    \right).                                                     \tag{W6}
\]
\(Y_0\) 可以落在热峰以前相距正比例的地方。若直接对 \(\log Z(Y_0,x)\) 求导，这里的比较可能丢掉指数因子。

给出 W6 的统一性证明。沿任一企图使常数发散的列，取子列使 \(x,y,z\) 收敛，\(A(x)\to A_*>0\)。在当前 \(x\) 变动的短轴上使用 [#302 L2](../physical-peakturn302/Negative.md)。该处固定两旁观边为一，所用前件只有固定稍宽紧段的 A277.2、同史实热谱和 R2，均对本列旁观边一致。具体地，\(\sum\lambda_i^2e^{\lambda_i}\) 有界，所以可取固定 \(d\) 个趋于 \(A_*\) 的副本，余根留正间隔。去平台函数 \(Z(Y,x+v)-h\) 在稍宽复矩形有 \(e^{C Y}\) 的统一上端，实段由 W4，竖段由实部处的二差和积分得到。用 L2 对 \(s^2(1-s)^2,\ s=e^{\eta\lambda_i}\) 的行列式分隔这 \(d\) 份，再以 [PK11](../physical-peak142/README.md) 同一多项式矩阵配到四阶。对各个 \(Y\in[Y_0,2CL]\) 只读 \(v=0\) 处前两阶导，故固定当前层的 \(Y\) 后配对不产生任何导数误差。余谱在这三项中的误差相对 \(e^{Y A(x)}\) 均为 \(O(e^{-\epsilon' L})\)。因此可同时写成
\[
 Z(Y,x+v)-h\ \simeq\ \operatorname{Tr}e^{Y H(v)},\quad
     H(0)=\operatorname{diag}(\lambda_1,\ldots,\lambda_d).
\]
符号仅表示上述带导数的近似。\(J=H'(0),K=H''(0)\) 一致有界，**与 \(Y\) 无关**。正性与 \(G'\) 的上端随即成立。

令 \(\sigma_Y=e^{YH(0)}/\operatorname{Tr}e^{YH(0)}\)，以 [P8](Tilt.md) 中的 \(W_Y\ge0\) 记首簇内部的积分方差。用矩阵指数微分，得
\[
 G''=Y_0^2 W_{Y_0}+Y_0\operatorname{Tr}(\sigma_{Y_0} K)
                              +O(e^{-\epsilon'' L}).
\]
当 \(V\ge Y_0\)，逐指标有 \((\sigma_V)_i\le d(\sigma_{Y_0})_i\)，因为先从各根减去同一首值。P8 的积分权逐项非减、正齐次，用 \(Y_0\) 的最优中心得 \(W_V\le d W_{Y_0}\)。在 W6 的条件下平台的相对质量至多 \(L^{-3}\)，混合造成的二阶项为 \(O(1/L)\)。代入
\(\ell_{xx}(V,x)=V^2 W_V+O(L)\)
即得 W6。沿企图违界的子列仅付固定常数，排除了其存在。不曾假定所有层能同时选到固定的第 \(d\) 个和第 \(d+1\) 个根的间隔。

在 \(A(x)\ge a_0\) 定 \(R_L(x)=L+|G''(x)|\)，其余取 \(L\)。由 \(A\) 凸，前者在 \(I\) 内至多占两段，允许端点单独计入。在每段上
\[
 \int |G''|\le G'(\mathrm{右})-G'(\mathrm{左})+2C_4 L|I|
                    \le C_5 L .                                  \tag{W7}
\]
这给 W1 的积分上端。也可在这两段各把 \(R_L\) 换成
\(L+G''+2C_4L\)，只会增大。若 \(I\) 上 \(A\) 恰取 \(a_0\)，W6 仍在略宽邻域适用。

## 3　穿过平台而无对数损失

记 \(cL\le Y\le CL\)。所有长边移动均保持 \(x,y,z\) 不变。实 \(Y\) 上若 \(M(Y,x)<1\)，W1 直接成立。否则可用 [P2](Tilt.md) 对任意 \(Y_-<Y<Y_+\) 且差 \(o(L)\) 作
\[
 M(Y,x)\le e^{Cuv/L} M(Y_-,x)^{v/(u+v)}
                   M(Y_+,x)^{u/(u+v)},\quad u=Y-Y_-,\quad v=Y_+-Y .
                                                                    \tag{W8}
\]
P2 在本段的常数一致，见 [G2 前的证明](Profile.md)，其中 \(N=2\lceil Y\rceil\)，半热时矩只需 [A1](../physical-longangle310/Axis.md) 的 \(e^{C L}\) 上端。对数迹 \(|\ell_Y|\le C\)，故移动有界距离时分母只差固定倍率。

若 \(Y A(x)\le L-8\log L\)，先用紧邻的 \(x\) 整倍数夹住，重合时直接使用。两个端点都可用 W3，且 \(Z\ge h-O(L)\)，所以两端归一矩至多 \(O(L^2)\)。由 W8 即可。特别 \(A(x)<a_0\) 在此情形。

其余情形 \(A(x)\ge a_0\)，取
\[
 Y_- = x\left\lfloor (Y-\sqrt L)/x\right\rfloor,\qquad
 Y_+ = x\left\lceil (Y+12 a_0^{-1}\log L)/x\right\rceil .
\]
右端 \(Y_+ A\ge L+4\log L\)，由 G2、B7、[R6](Rigid.md) 和 W6，
\[
 M(Y_+,x)\le C L^4 R_L(x)e^{Y_+ A}.
\]
用到 \(Z(Y_+,x)\le C e^{Y_+ A}\)，这是首指数有正下端时从一时二阶导积分两次得到的 [P5](Tilt.md)。左端 W3 给
\(M(Y_-,x)\le C L^{10}e^{Y_- A}\)，因为
\[
 Z(Y_-,x)e^{-\epsilon L-Y_- A}
                  \le C(e^{8\log L+C\sqrt L}+1)e^{-\epsilon L}=o(1).
\]
W8 中两端指数恰线性抵消。左端权 \(\eta=O(\log L/\sqrt L)\)，故
\[
 \mathcal M(Y,x)
 \le C e^{C\log L/\sqrt L} L^4 R_L(x) (L^6/R_L(x))^\eta
 \le C' L^4 R_L(x).
\]
这证明 W1。只需在 \(I\) 稍宽段做上述常数估计。实形状连续性也可由 A1 稍短时的更高阶矩及 [Transfer](../physical-rootmarks308/Transfer.md) 的有限角色谱逼近获得。若不读上确界的可测性，W2 的左边直接用外测度亦可。

## 4　一个只涉及普通峰头的反查

取 \(Z_0(t,x)-h=\exp(t(a+u(x-1)))+\exp(t(a-u(x-1)))\)，\(a,u>0\)。在 \(Y_0\) 的去平台对数导数之差是
\(2Y_0 u\tanh(Y_0u d)\)（区间 \([1-d,1+d]\)），而中心二阶导恰为 \(Y_0^2 u^2\)。故 W7 的 \(O(L)\) 总量仍可允许一个宽 \(1/L\) 的高峰。这个检验只排从首簇积分直接推原点小量，未给出满足全部真缝的反例。

W1 用的是逐层同一只完整热谱，未将原格长度选取搬进已经做过的极限；每个实点可先用相容有限菜单取尽，再在同一实表上积分。可以在整段选好形状，不能声称对指定的等边下穿点也有五次幂。原三种物理对照及结论边界见[首页](README.md)。
