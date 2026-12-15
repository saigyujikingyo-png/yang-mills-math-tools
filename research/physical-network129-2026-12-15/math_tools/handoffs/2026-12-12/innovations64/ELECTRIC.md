# 单条原电边的连续分割和两种跳率

本页限于基本表示的 \(SU(2)=S^3\)。四元数内积是实归一迹，单位球取半径一。记 \(-\Delta\) 的表示特征值为 \(n(n+2)\)，表示维数为 \(n+1\)，\(n=0,1,\ldots\)。\(h_t\) 是生成元 \(\Delta\) 的群热核，所有密度相对概率 Haar。原电缝的单边核去掉常数后是
\[
 K_\beta(x,y)=\frac{\exp(\beta x\cdot y)}
                         {\int\exp(\beta x\cdot z)\,dz}.
\]
本页 \(\beta>0\)。[Kent 1977](https://doi.org/10.1112/plms/s3-35.2.359) 给出球面 von Mises–Fisher 分布的无限可分性。下面独立推导这里所需的群卷积半群，定量保留两段正跳测度。

**单边结论。** 令
\[
 \psi_\beta(\lambda)=\log\frac{I_1(\beta)}
                                  {I_{\sqrt{1+\lambda}}(\beta)} .
\]
存在正的测度 \(\nu_\beta\) 使
\[
 \psi_\beta(\lambda)=\int_0^\infty(1-e^{-t\lambda})\,\nu_\beta(dt),
 \qquad C_u=\exp[-u\psi_\beta(-\Delta)],\qquad C_1=K_\beta.       \tag{A1}
\]
\(C_u\) 是保持常数、对称的正卷积半群。记
\[
 Q_\beta(x,dy)=\int h_t(x^{-1}y)\,\nu_\beta(dt)\,dy,\qquad
 B_\beta(x,dy)=\frac{{\bf1}_{d(x,y)\le r_0/\beta}\,dy}
                          {|B(1,r_0/\beta)|}.
\]
存在固定 \(r_0>0,c_0,c_1>0\)，对充分大 \(\beta\) 有
\[
          Q_\beta(x,dy)\ \ge\
          c_0\beta B_\beta(x,dy)+ c_1 e^{-2\beta}dy.               \tag{A2}
\]
\(Q_\beta\) 可有无限总率，对光滑函数的平方差积分有限。式 (A2) 第一项给所有原边以 \(1/\beta\) 角尺度、总率 \(\asymp\beta\) 的局部运动。第二项允许整条原边的任意跳变。

## 1　从径向方程得到正表示

由三球 Haar 角密度 \((2/\pi)\sin^2\theta\)、特征标
\(\sin((n+1)\theta)/\sin\theta\) 以及一次分部积分，\(K_\beta\) 的第 \(n\) 个乘子是 \(I_{n+1}(\beta)/I_1(\beta)\)。下面验证该乘子的正实数次幂确实为正卷积。

取 \(\operatorname{Im} z>0\)，\(v=\sqrt{1+z}\) 取正实部，\(f_z(u)=I_v(e^u)\)。由[修正 Bessel 方程和原点级数](https://dlmf.nist.gov/10.25)，
\[
 f_z''=(e^{2u}+1+z)f_z,\qquad
 f_z(u)\sim e^{vu}2^{-v}/\Gamma(v+1)\quad (u\to-\infty).
\]
故 \( \operatorname{Im}(f'_z\overline{f_z})(l) =
\operatorname{Im} z\int_{-\infty}^l |f_z(u)|^2du>0\)。分母不会为零，且
\[
 m_z(r)=\frac{r I'_{\sqrt{1+z}}(r)}{I_{\sqrt{1+z}}(r)}
\]
为上半平面取值于上半平面的解析函数。它在实轴 \((-1,\infty)\) 实解析并取实值。于是有
\[
 m_\lambda(r)-m_0(r)
     =b_r\lambda+\int_{[1,\infty)}
                         \frac{\lambda}{s(s+\lambda)}d\rho_r(s),
                    \qquad \lambda\ge0,\quad b_r,\rho_r\ge0 .         \tag{A3}
\]

为明确 (A3) 的归一，用圆盘变换 \(z=i(1+w)/(1-w)\)，对 \(\operatorname{Im}m_z\) 在半径趋一的圆上用 Poisson 公式。圆上测度总量恒为 \(\operatorname{Im}m_i\)，弱极限在盘内给原正调和函数。边界点一的原子给 \(b_r\operatorname{Im}z\)，其余经 \(w=(x-i)/(x+i)\) 推回为 \((1+x^2)\operatorname{Im}z/|x-z|^2\) 对一份有限正测度的积分。在有连续边值的开区间上，乘 \(1+x^2\) 后测度密度为 \(\pi^{-1}\operatorname{Im}m_{x+i0}(r)\)，可由半径极限和角变换的导数直接读出。所以只留 \(x=-s\le-1\)。取调和共轭，再减去零点处实常数即得 (A3)。表示测度唯一，也可由边界积分的弱极限取成关于 \(r\) 可测。对 \(s=1+k^2,\ k>0\)，取 \(v=ik\)。此时 Wronskian 在整个实 \(u\) 轴恒定，由原点级数为 \(k/|\Gamma(1+ik)|^2\)，严格为正。因此在这一段分母仍非零，且
\[
        \frac{d\rho_r(s)}{ds}
           =\frac{k}{\pi|\Gamma(1+ik)|^2 |I_{ik}(r)|^2}.              \tag{A4}
\]

固定 \(\lambda\ge0\) 时[大参数展开](https://dlmf.nist.gov/10.40#E1)使 \(I_{\sqrt{1+\lambda}}(r)/I_1(r)\to1\)，故
\[
   \psi_\beta(\lambda)=\int_\beta^\infty
                          [m_\lambda(r)-m_0(r)]\,\frac{dr}{r}.
\]
由实阶 \(I_v(\beta)\ge(\beta/2)^v/\Gamma(v+1)\)，固定 \(\beta\) 时 \(\psi_\beta(\lambda)=O_\beta(\sqrt\lambda\log(2+\lambda))\) 于无穷处。故 (A3) 中非负线性系数的积分为零。将 \(\lambda/[s(s+\lambda)]\) 写成 \(\int_0^\infty (1-e^{-t\lambda})e^{-st}dt\)，得到
\[
 \nu_\beta(dt)=dt\int_\beta^\infty\int_{[1,\infty)}
                            e^{-st}\,d\rho_r(s)\,\frac{dr}{r}.       \tag{A5}
\]
在 \(\lambda=1\) 取值知 \(\int(1\wedge t)\nu_\beta(dt)<\infty\)。先截去 \(t\) 接近零的部分，用以群热核为跳转的复合 Poisson 过程得到正概率核，再放开截断。各表示乘子收敛，紧群上的概率弱极限唯一，故 (A1) 成立。任意固定 \(u>0\)，由 Bessel 级数，乘子随 \(n\) 超多项式衰减，核光滑。对光滑函数，生成元可逐个 \(t\) 用 \(h_t*f-f\) 积分，小 \(t\) 时此差一致为 \(O_f(t)\)。这也说明平方差公式无需对一次差的绝对积分作假设。

## 2　Haar 公共跳率

取 \(1\le k\le2,\ \beta\le r\le\beta+1\)。由级数和
\(|\Gamma(j+1+ik)|\ge|\Gamma(1+ik)|j!\)，
\[
        |I_{ik}(r)|\le I_0(r)/|\Gamma(1+ik)|
                     \le C e^r/\sqrt r.
\]
故 (A4) 在此段至少为 \(c r e^{-2r}\)。在 (A5) 只取 \(2\le s\le5,\ 1\le t\le2\) 便得到 \(\nu_\beta([1,2])\ge c e^{-2\beta}\)。群热核在 \(t\ge1\) 至少为
\(1-\sum_{m\ge2}m^2e^{-(m^2-1)}>0\)。这给 (A2) 的第二项。

## 3　小角度跳率

为避免对渐近级数的阶数参数求导，令 \(v(t)=1-e^{-t}\)，\(m_j=\int v^j d\nu_\beta\)。只需将 \(\lambda=1,2,3\) 代入 \(\psi_\beta\)，用二项式组合。具体用 [DLMF 10.40.1](https://dlmf.nist.gov/10.40#E1) 和[系数 10.17.1](https://dlmf.nist.gov/10.17#E1)，把 \(e^{-\beta}\sqrt{2\pi\beta}\, I_{\sqrt{1+\lambda}}(\beta)\) 展开至五阶。第 \(j\) 项的系数 \(a_j\) 从 \(a_0=1\) 由
\[
      a_j=-a_{j-1}\frac{4+4\lambda-(2j-1)^2}{8j}
\]
生成，负对数级数的系数 \(b_j=-a_j-\sum_{i<j,\ i\ge1}(i/j)b_i a_{j-i}\)。减去 \(\lambda=0\) 后即可逐项复核
\[
 \begin{aligned}
 m_1&=\psi_\beta(1)=1/(2\beta)+O(\beta^{-2}),\\
 m_2&=2\psi_\beta(1)-\psi_\beta(2)=1/(12\beta^3)+O(\beta^{-4}),\\
 m_3&=3\psi_\beta(1)-3\psi_\beta(2)+\psi_\beta(3)
                            =3/(40\beta^5)+O(\beta^{-6}).
 \end{aligned}                                                       \tag{A6}
\]
在 \(v<1/(48\beta^2)\) 与 \(v>16/\beta^2\) 上，二次矩之和至多
\(m_1/(48\beta^2)+\beta^2 m_3/16\)。故中间区间保留至少 \(c/\beta^3\) 的二次矩，质量至少为 \(c'\beta\)。该区间在 \(1/(48\beta^2)\le t\le 32/\beta^2\) 内。

当 \(0<t\ll1,\ \theta\le c\sqrt t\) 时 \(h_t(\theta)\ge c' t^{-3/2}\)。例如在级数
\[
 h_t(\theta)=e^t\sum_{m\ge1}m e^{-m^2 t}\frac{\sin(m\theta)}{\sin\theta}
\]
中保留 \(m\le1/\sqrt t\)，余下可能为负的项从 \(m\ge\pi/(c\sqrt t)\) 开始，其绝对值用 \(m^2e^{-(m^2-1)t}\) 界住，取 \(c\) 充分小即可。角零点取连续值。在上面的小 \(t\) 段选择 \(r_0<c/\sqrt{48}\)，用球体积 \(\asymp\beta^{-3}\) 得 (A2) 第一项。两段 \(t\) 互不相交，可同时保留。

上述分割只作用于原电缝内部。没有将含磁半权的整步转移的分数次幂当作逐点正核，也没有宣称任意紧单群的原电核无限可分。
