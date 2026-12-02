# 四维 Wilson 盒内任意固定阶时间差的壳方差

取半宽 \(R\) 的四维 \(SU(2)\) Wilson 盒，外部链接固定为单位元。\(\mathcal E_w\) 记录两端未同时落在 \(B_w=[-w,w]^4\) 内的全部边。\(Y_t=\beta(1-\operatorname{ReTr} U_{12}(0,0,0,t)/2)\) 是时刻 \(t\) 的同向空间面标量。对整数 \(h\ge1\) 写 \(\Delta_h f(t)=f(t+h)-f(t)\)。对每个固定阶 \(k\ge1\)，在 \(R\ge3w+5,\ kh\le w/4\) 时有
\[
 \boxed{\ \lim_{\beta\to\infty}\operatorname{Var}\!\left(
      \mathbb E[\Delta_h^kY_0\mid\mathcal E_w]\right)
        \asymp_k h^{2k}w^{-8-2k}.\ }                                  \tag{1}
\]
先固定 \(R,w,h\) 取弱耦合极限。比较常数可随 \(k\) 改变，对其余盒参数一致。这里估计的是条件均值在外部 Wilson 场下的方差。[单面、一步时间差与有限维条件极限](shell_variance.md)

## 由有限个面构成的二次型

记 \(e_t\) 为相应有向单位面，\(I_b\) 为两端均在 \(B_b\) 的边。以计数内积定义曲率子空间 \(\mathcal H_b=d\mathbb R^{I_b}\)，边势按零延拓，所有混合面皆计入。写 \(P_b\) 为其正交投影，\(Q=P_R-P_w\)，\(X_t=Qe_t\)。置 \(c_j=(-1)^{k-j}\binom{k}{j}\) 和
\[
       D=\sum_{j=0}^k c_j\,e_{jh}\otimes e_{jh},\qquad
       QDQ=\sum_{j=0}^k c_j\,X_{jh}\otimes X_{jh}.
\]
对这 \(k+1\) 个面同时应用固定盒条件 Laplace 极限。每种颜色的条件均值曲率具有协方差 \(Q\)，三种颜色独立。条件内的高斯协方差只给确定常数。减去均值后，极限可写为三份 \((\langle g,QDQg\rangle-\operatorname{Tr}QDQ)/2\) 的和，其中 \(g\) 为有限面空间中的标准实高斯。原有限盒估计给每个 \(\beta p\) 一致四阶矩，条件 Jensen 和有限求和足以传递二阶矩。因此 (1) 左侧精确等于 \(\tfrac32\|QDQ\|_{\mathrm{HS}}^2\)。

## 时间差的上界

只要 \(t\ge0,\ t+jh\le w/4\)，对 \(0\le j\le k\) 有
\[
                     \|\Delta_h^jX_t\|_2\le C_j h^j w^{-2-j}.          \tag{2}
\]
取全格边势 \(A_t=\Delta_{\rm lat}^{-1}d^*e_t\)，其曲率是 \(P_\infty e_t\)。按二进频带估计 Fourier 乘子 \(d^*/\sum_i|e^{iq_i}-1|^2\)，每个单位格差分增加一个零点阶，故 \(|\nabla^\ell A_0(x)|\le C_\ell(1+|x|)^{-3-\ell}\)。把 \((T_h-I)^j\) 展开成 \(h^j\) 个平移的单位 \(j\) 阶差。在 \(|x|_\infty\ge w/2\) 所有源位置与 \(x\) 的距离均可比于 \(|x|_\infty\)，因此差分边势和其旋度分别至多为 \(C_jh^j(1+|x|)^{-3-j}\)、\(C_jh^j(1+|x|)^{-4-j}\)。在 \(B_{w/2}\) 与 \(B_{3w/4}\) 之间用斜率 \(O(w^{-1})\) 的截断把边势限制到 \(I_w\)。尾部和截断层的总平方误差至多 \(C_jh^{2j}w^{-4-2j}\)。嵌套性给 \(\|Qf\|\le\|(P_\infty-P_w)f\|\)，遂得 (2)。[单面 Fourier 截断证明](shell_variance.md) · [Uchiyama 的全格 Green 函数渐近](https://doi.org/10.1112/S0024611598000458)

由离散乘积律，\(\Delta_h^k(X\otimes X)_0\) 是次数分别为 \(j,k-j\) 的两因子时间差之张量积的和，带二项式系数和移位，所用时间均在 \([0,kh]\)。秩一张量的 Hilbert–Schmidt 范数是两因子范数之积。代入 (2) 即得 \(\|QDQ\|_{\mathrm{HS}}\le C_k h^k w^{-4-k}\)。

## 实现下界的离散调和边势

在 \((s,t)=(x_3,x_4)\) 平面写 \(L_sf(s)=f(s+1)-2f(s)+f(s-1)\)，\(L_t\) 同理。令 \(B_0=1\)。逐次取唯一偶多项式 \(B_r(0)=0,\ \deg B_r=2r,\ L_s B_r=B_{r-1}\)。存在唯一性来自 \(L_s(s^{2r})=2r(2r-1)s^{2r-2}+\) 低次项。令
\[
       H_k(s,t)=\sum_{r=0}^{\lfloor k/2\rfloor}
                       (-1)^r B_r(s)\,L_t^r(t^k).
\]
\((L_s+L_t)H_k=0\) 由相邻项消去及 \(L_t^{\lfloor k/2\rfloor+1}(t^k)=0\) 得到。总次数至多 \(k\)，且 \(H_k(0,t)=t^k\)。取边势唯一非零分量 \(a^{(k)}_2(x)=x_1H_k(x_3,x_4)\)。它与 \(x_2\) 无关，故 \(d^*a^{(k)}=0\)。每个分量在全格上离散调和，因此 \(d^*d a^{(k)}=0\)。

把边势乘以在 \(B_{w+2}\) 为 1、在 \(B_{2w+4}\) 外为零的一阶差分 \(O(w^{-1})\) 截断，取其曲率 \(F_k\)。它属于 \(\mathcal H_R\)，并且在 \(I_w\) 中 \(d^*F_k=0\)，故 \(QF_k=F_k\)。未截断边势在过渡层至多为 \(C_k w^{k+1}\)，其单位差至多为 \(C_k w^k\)。过渡层和内部共有 \(O(w^4)\) 个面，从而 \(\|F_k\|_2\le C_k w^{2+k}\)。沿探针直线 \(\langle e_t,F_k\rangle=t^k\)。同法用 \(H_0=1\) 得 \(\langle e_t,F_0\rangle=1,\ \|F_0\|\le Cw^2\)。于是
\[
        \langle F_0,QDQF_k\rangle=\sum_{j=0}^k c_j(jh)^k=k!h^k .
\]
用两场的范数相除给 \(\|QDQ\|_{\mathrm{HS}}\ge c_k h^k w^{-4-k}\)，与上界合得 (1)。

例如 \(B_1=s^2/2,\ B_2=(s^4-s^2)/24\)，从而 \(H_4=t^4-6s^2t^2+s^4-2s^2\)。末项正好抵消普通四次调和多项式留下的离散常数误差。在 \(h=2\) 时五个时间面的带符号配对为 \(384=4!\,2^4\)。对称的二阶差 \(Y_h+Y_{-h}-2Y_0\) 也可将同证明平移到 \([-h,h]\)，只需 \(h\le w/4\)，其方差为 \(\asymp h^4 w^{-12}\)。固定物理宽度或指定纯相仍须控制真实大体积 Wilson 外部和重整化场的条件均值。[物理尺度的待证比值](shell_variance.md)
