# 同三接缝的时间比与完整四维 Wilson 的有效质量

记 \(S=T/\lambda_0\)，\(\lambda_0\) 为一个有限空间的 Perron 值。取 \(A=v_1v_2,\ F=(1-v_1)(1-v_2)\)，其中 \(v_i=(1-\cos(sp_i))/(1-\alpha_Q)\)，\(\alpha_Q=\min_k\cos(2\pi k/Q)\)。置 \(a_n=\operatorname{Tr}(AS^n),\ f_n=\operatorname{Tr}(FS^n),\ u_n=a_n/f_n\)。下文有效质量 \(m(n,k)=-k^{-1}\log(u_{n+k}/u_n)\) 用每格步为单位；除以格距 \(a\) 得物理能量。原排程的 \(Q=P/s\) 是 4 的倍数，\(\alpha_Q=-1\)。若三格控制实验采用 \(Q=3\)，前两节特别写为偶 \(Q\) 的恒等式需另用三格权，第三节的谱界仍适用。[三接缝的软权及正分母](mixed_doubling.md#改变时间周期的有限格检验) · [原排程](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Lattice/Scale.lean#L28-L76)

## 用三种正接缝上的一张面读出时间比

在偶 \(Q\) 和空间立方对称下，裸配分分别为 \(Z_0,Z_1,Z_d\)，对应普通、轴移 \(se_1\) 与面对角移 \(s(e_1+e_2)\)。真实转移给
\[
 u_n=\frac{Z_0-2Z_1+Z_d}{Z_0+2Z_1+Z_d}=\tanh L_n,\qquad
 L_n=\tfrac12\log\frac{Z_0+Z_d}{2Z_1}\ge0.
\]
故沿原物理格实际上 \(u_n\le1\)。令 \(p_\eta(n,\beta)\) 为该正接缝中单处六类面半迹的均值，同一取向在各位置等价。在在线性耦合 \(\beta\) 的真 Wilson 作用中，固定所有格数积分得
\[
 L_n(\beta)=3nV_s\int_0^\beta
 \left[\frac{Z_0p_0+Z_dp_d}{Z_0+Z_d}-p_1\right](n,v)\,dv.            \tag{1}
\]
因为 \(\partial_\beta\log Z_\eta=6nV_s p_\eta\)，若采用 \(e^{-\beta(1-\chi_p/2)}\) 还需统一减去 \(6nV_s\)，在差中恰相消。三项在 \(\beta=0\) 的配分相等。式 (1) 保留了各接缝的符号，相对配分也可由 \(\partial_\beta\log(Z_d/Z_0)=6nV_s(p_d-p_0)\) 从零积分得到。固定 \(n\ge3\) 和有限空间，强耦合最小管给括号首项 \(\beta^{4n-1}/4^{4n}\)。只有组合的积分必为非负。[Wilson 配分及 Haar 归一](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L26-L87) · [Giusti、Meyer 移位配分](https://arxiv.org/abs/1011.2727)

对任何 \(\beta\)，相邻时间比的变化还可通过两份带权能量的相对涨落求得。格步能量 \(e_j=-\log(\lambda_j/\lambda_0)\)，用 \(\mu_{W,n}(j)=W_j e^{-ne_j}/\operatorname{Tr}(WS^n)\)，\(W=A,F\)。若 \(n>h\ge1\)，则
\[
 d_n=\log\frac{u_{n-h}u_{n+h}}{u_n^2}
   =\log\frac{\mathbb E_{\mu_{A,n}^{\otimes2}}\cosh[h(e_j-e_l)]}
                   {\mathbb E_{\mu_{F,n}^{\otimes2}}\cosh[h(e_j-e_l)]}. \tag{2}
\]
逐项乘两个正迹即可。共同平移不变的独立隐能谱因子在两份碰撞中按同一因子消去。若 \(n_j=n_0+jh\)，相邻离散质量满足
\[
 m(n_j,h)=m(n_0,h)-h^{-1}\sum_{i=1}^j d_{n_i}.
\]
因此累计正部 \(\sum (d_{n_i})_+\) 的上界，加一次初始斜率，便可给后续各比值下界于质量意义下的衰减。若 \(ah\) 是固定物理厚度，两者均除以该真实厚度。这里要求的是带权与参考两组能差涨落之比，不要求所有能级逐个配对。

## 对带符号得分作一次 Wilson 延长

令 \(J_\pm=(I\pm U_1)(I\pm U_2)/4\)，偶 \(Q\) 下 \(J_-^*J_-=A,\ J_+^*J_+=F\)。以 \(K_b=T^b\) 的正核记 \(S_b(x,z)\) 为在第二端把四次移位取正平均的核，\(C_b(x,z)\) 为相应的混合差核。令 \(g_b=C_b/S_b\)，\(|g_b|\le1\)，且在正律 \(\sigma_b(dx,dz)=S_b(x,z)^2dx dz/\operatorname{Tr}(F T^{2b})\) 下，\(u_{2b}=\mathbb E_{\sigma_b}g_b^2\)。在 \(\sigma_{b+k}\) 抽取 \((y,z)\) 后，按密度 \(K_k(y,x)S_b(x,z)/S_{b+k}(y,z)\) 取中点 \(x\)。条件期望是 \(g_{b+k}(y,z)\)，中点与旧远端的边缘相对 \(\sigma_b\) 的密度为
\[
 r(x,z)=\frac{S_{b+2k}(x,z)}{S_b(x,z)}
                 \frac{\operatorname{Tr}(F T^{2b})}{\operatorname{Tr}(F T^{2b+2k})}.
\]
于是有不含全谱配对或总热迹的精确关系
\[
 \frac{u_{2b+2k}}{u_{2b}}
   =\left(1+\frac{\operatorname{Cov}_{\sigma_b}(g_b^2,r)}{u_{2b}}\right)
     \left(1-\frac{\mathbb E_{\sigma_{b+k}}\operatorname{Var}(g_b(X,z)\mid y,z)}
                       {\mathbb E_{\sigma_b}(r g_b^2)}\right).          \tag{3}
\]
第二个方差可按同一正钉桥取两份独立中点，并用得分差平方的一半读取。第一因子来自改变实际圆长；它只看得分平方所见的边缘变化。该式跟踪两个不同的热圆。

若只需一个固定 \(N=2B\) 的真实 \(u_N\)，相同四个移位有更简的形式。将 \(\sigma_b\) 换为 \(S_b(x,z)S_{N-b}(x,z)\,dx dz/\operatorname{Tr}(FT^N)\)，只在第一坐标卷积；中点核 \(K_k(y,x)S_b(x,z)/S_{b+k}(y,z)\) 现在恰好保留旧边缘。初端 \(b=0\) 取四角标签 \(d\in\{0,1\}^2\)，联合权为 \(S_N(U_d z,z)dz/[4\operatorname{Tr}(FT^N)]\)，\(x=U_dz\)，端点可在规范轨道商上定义。初始得分 \((-1)^{d_1+d_2}\) 平方恒为一，各步得分都是对同一符号的条件期望，末端平方均值恰为 \(u_N\)。四个标签边缘等重由空间反射得到；给定完整 \(z\) 时仍要保留所写权。这样固定终圆的每次损失都只来自正条件方差。

## 真实四维模型的两种时间尺度

以下取固定的充分小正 \(\beta\)，\(q=128e(e^\beta-1)<1\)。空间边长均至少为 5，粗平移在所用两个方向都非恒等。存在对体积、粗移距均一致的
\[
     r_\beta=(\beta/4)^4[1-O(\beta)]>0
\]
及常数 \(c>0\)，使任意 \(n\ge1\) 同时满足
\[
      a_n\ge cV_s r_\beta^n,\qquad
      a_n\le\operatorname{Tr} S^n-1,\qquad
      1\le f_n\le\operatorname{Tr} S^n.                                \tag{4}
\]
为证第一式，取一个方向的空间基本面，\(\phi_x=(\chi_x-\langle\Omega,\chi_x\Omega\rangle)\Omega\)，\(\chi_x=\operatorname{Tr}U_{p+x}\)。其全部平移的 Gram 绝对行和有共同上界，故 \(\sum_x|\phi_x\rangle\langle\phi_x|\le C I\)。这可直接用高温有根簇验证：在一个面加源 \(z\)，在同一片各面加源 \(h\epsilon_y,\ |\epsilon_y|\le1\)。对数中依赖 \(z\) 的簇锚定在指定面，其复圆盘界独立于空间和时间圆长。Cauchy 界住 \(\partial_z\partial_h\log Z\) 后取协方差的符号作 \(\epsilon_y\)，再于固定空间取真空极限。[强耦合有根簇与局部源的界](thermal_tube_cost.md)

令 \(X_x=(1-U_1)(1-U_2)\phi_x\)。Haar 极限四张不同平移方环相互正交，故 \(\|X_x\|^2=4+O(\beta)\)。单步只有同一空间面可由四张时间面封成最小管，因此 \(\langle X_x,SX_x\rangle=4(\beta/4)^4+O(\beta^5)\)。有限的交叉余项同样由有根簇对所有空间移距一致。正谱 Jensen 给 \(\langle X_x,S^nX_x\rangle\ge c r_\beta^n\)。将上段的 Bessel 界与 \(AS^n\) 取迹，利用 \(\langle X_x,S^nX_x\rangle=4(1-\alpha_Q)^2\langle\phi_x,AS^n\phi_x\rangle\)，得 (4)。其他两界只用 \(A\) 杀去真空、\(F\) 在真空上等于一。

令 \(\epsilon_n=\tfrac12 nV_s q^{4n}\)。在 \(n\ge3\) 时，真实热管界给 \(\operatorname{Tr}S^n\le e^{\epsilon_n}\)，且有限空间非真空转移范数至多 \(q^4\)。于是任意 \(k\ge1\)，
\[
  m(n,k)\ \ge\ 4\log(1/q)-\epsilon_n/k .
\]
另取 \(3\le n_0<n,\ \epsilon_{n_0}\le1\)，则
\[
  m(n,k)\ \le\ -\log r_\beta+
      \frac{n_0\log(q^4/r_\beta)+\log(C n_0/c)}{n-n_0}.              \tag{5}
\]
上界利用 \(f_{n+k}\le f_n\)、正迹 \(a_n\) 的对数凸性，遂有
\(k^{-1}\log(a_{n+k}/a_n)\ge(n-n_0)^{-1}\log(a_n/a_{n_0})\)。
由 (4) 及 \(a_{n_0}\le e^{\epsilon_{n_0}}-1\le C n_0 V_s q^{4n_0}\) 即得。下界则用 \(a_{n+k}/a_n\le q^{4k}\)、\(f_n/f_{n+k}\le e^{\epsilon_n}\)。因此选 \(n_0=C_\beta\log(2+V_s)\) 后，在 \(n/\log(2+V_s)\to\infty\) 时，对所有 \(k\) 一致，
\[
    4\log(1/q)-o(1)\ \le\ m(n,k)\
       \le\ 4\log(4/\beta)+O(\beta)+o(1).                              \tag{6}
\]
这里先固定小正 \(\beta\) 取所述大盒、长圆极限，再取 \(\beta\downarrow0\)，同一实际三接缝离散质量的首对数系数为四。取 \(n\) 与 \(V_s^{1/3}\) 同阶满足此条件。热迹只用于已知的强耦合实例；(1)–(3) 对原有限 Wilson 格的裸耦合无此限制。[真实四维完整质量隙及热管的显式上界](thermal_tube_cost.md#哪些簇在时间圆加倍时留下来) · [强耦合热管原始计算](https://arxiv.org/abs/0805.1163)

反过来，固定两个步数 \(3\le n<n+k\)，再取足够小且固定的正 \(\beta\)，令 \(V_s\to\infty\)。对同一轴移及对角移，绕时管给 \(-V_s^{-1}\log R_\eta(l)=3(\beta/4)^{4l}+O_l(\beta^{4l+1})>0\)，\(l=n,n+k\)，余项对空间一致。故 \(R_\eta(l)\to0\)，\(u_n,u_{n+k}\to1\)（偶 \(Q\)），\(m(n,k)\to0\)。同一个存在体积一致真空隙的四维作用，短圆实测比值和立方长圆比值可以相差许多数量级。在原弱裸耦合轨迹、固定正物理时间增量上，目前仍无 (6) 所需的动力学上界。[非零移位的原格最小管及余项](local_thermal_curvature.md#真实四维基本面绕时管与控制模型) · [有理区间复算](mixed_time_ratio.py)

为了只用严格的现成常数作一次区间验证，取极小的真实正 \(\beta=10^{-80}\)，\(n=3,k=1\)。各空间边长为 8 时，脚本以有理数证明 \(u_4/u_3\) 与 \((\beta/4)^4\) 的相对差小于 \(10^{-18}\)。同一 \(\beta,n,k\) 而空间边长取 \(10^{512}\) 时，\(|u_4/u_3-1|<10^{-29}\)。两者由带余项的四维绕时管估计计算；后一个尺度用来给出同一参数下显式的有限体积反差。
