# 四阶汇合、逐方向简化与有限部的收敛速率

先用 [FRAME](FRAME.md) 和 [BLOCK](BLOCK.md) 的统一记号。本页把四阶写成可逐动量计算的形式，并将 [同轮 FINITE (21)–(23)](../spatial-anisotropy73/FINITE.md) 的立方收敛加强为所有有界长宽比上的有速率展开。

## 1　可计算的有限格公式

[PROJECT (1109)](PROJECT.md) 中 \(R_{\rm el}\) 的原核定义是 [METRIC (1093),(1097)](METRIC.md)，与三次共同标量 \(s\) 的定义相互独立。只为以下简写，代入 [MOMENT (E28)](../small-coulomb73/MOMENT.md) 的同一电矩。令 \(T_a\) 为所用表示中的李代数正交基，
\[
 \begin{split}
   t_\rho&=\frac{\operatorname{ReTr}((-\sum_a T_a^2)^2)}
                           {\dim_{\mathbb C}\rho},\qquad
   u_i=\frac1V\sum_{p\ne0} t_p(1-\ell_i/\ell),\qquad
   b_i=\frac{t_\rho}{2d}(1-u_i)-\frac{C_{\rm Ad}}8
                                      +\frac{C_{\rm Ad}}{12}u_i,\\
   n(p;\zeta)&=\coth\omega\,(\mathcal M_p(\zeta)/2-\Gamma_p(\zeta)),\\
   v(p;x)&=[s^4]\tfrac12\operatorname{Tr}_{E_p}\omega(Y(sx;p)),\\
   \mathcal N(\zeta)&=V\sum_i b_i|\zeta_i|^2+\sum_{p\ne0}n(p;\zeta).
 \end{split}                                                       \tag{1132}
\]
由 (E28) 的 \(C_{\rm Ad}|\zeta|^2/48\) 抵消 [KINETIC (1115)](KINETIC.md) 的慢 Weyl 项，另有 \(\sum_p\mathcal M_p/4\) 抵消 (1109) 内的对应负项。故 \(\mathcal N=N_f-C_{\rm Ad}I/48\)。特别对任意 \(L_i\ge4\)，取完整慢能 \(E\) 的等能投影和补空间约化预解，四次矩阵即
\[
\boxed{\begin{split}
 B_{4,E}={}&\left[K_{\mathcal N}+\sum_{p\ne0}v(p;x)
            -\tfrac1{12}\nabla Q\cdot\nabla V_2
            -V_2 R_E D_3-D_3 R_E V_2+V_2 R_E V_2 R_E V_2\right]_E\\
       &-\tfrac12\{[V_2 R_E^2 V_2]_E,[V_2]_E\}.
\end{split}}                                                       \tag{1133}
\]
\(V_2,D_3\) 见 [FRAME (1090)](FRAME.md)、[KINETIC (1116)](KINETIC.md)。真谱与真空均按 [BLOCK (1126)](BLOCK.md)。若只读 (1127)、(1130) 的对数和 \(O_A(V)\) 余项，无须使用 (E28) 或本页的精确常数。下文只用到 (E28) 的电矩，未用其余真空项的配方。

## 2　每个方向的实主项

沿用 [MAGNETIC (1118)](MAGNETIC.md) 的 \(X_i=-{\rm i}\operatorname{ad} x_i\)，写 \(Z=\sum_i\theta_i X_i,\ T=\sum_i X_i^2,\ |\theta|=1\)。对小动量 \(p=r\theta,\ r>0\)，有
\[
 \boxed{\begin{split}
 n(p;\zeta)&=r^{-3}n_*(\theta;\zeta)+O_G(r^{-1}|\zeta|^2),\\
 n_*(\theta;\zeta)&=C_{\rm Ad}
             \left(\tfrac12|\zeta|^2-\tfrac34|\theta\cdot\zeta|^2\right),\\
 v(p;x)&=r^{-3}v_*(\theta;x)+O_G(r^{-1}|x|^4),\\
 v_*(\theta;x)&=-\tfrac18\operatorname{tr}T^2+
         \tfrac34\operatorname{tr}(Z^2 T)-\tfrac58\operatorname{tr}Z^4+
                        \tfrac14\sum_j\|[Z,X_j]\|_{\rm HS}^2 .
 \end{split}}                                                      \tag{1134}
\]
这些余项的各阶 \(p\) 导数均可取相应的 \(O_{G,j}(r^{-1-j})\) 系数界。特别，相对于协变标量频率的修正在**每个方向**非负。

确实 \(n_*\) 由 (1096)、(1100) 直接展开。对 \(v_*\)，在 (1121) 中减去 (1122)，再加上 (1123)。向标量频率追加的项是
\[
   -\tfrac12\mathcal C
      +\tfrac14\sum_{i,j}(\delta_{ij}+\theta_i\theta_j)
                   \operatorname{tr}(X_i R_j^0)
       =\tfrac14\sum_j\|[Z,X_j]\|_{\rm HS}^2 .
\]
第一份和由 (1120) 抵消曲率常数，第二份和由交换子移项得到。球均值分别为 \(C_{\rm Ad}|\zeta|^2/4\) 和 \(5C_{\rm Ad}Q/12\)，与 (1112)、(1117) 一致。

为说明误差从 (1119) 的 \(O(r^{-2})\) 改善为 \(O(r^{-1})\)，在球面局部取平滑正交标架。把实际规方向符号除以 \(r\)，把磁 Hessian 除以 \(r^2\)，用 (1119) 的展开。两者作为 \(r,t\) 的实解析函数都能延拓到有符号的 \(r=0\) 邻域，且与球面坐标一起平滑。投影后的 \(Y(rtx;r\theta)/r^2\) 在 \(t=0,r=0\) 为单位。对其取平方根再乘 \(\omega(z)/\sqrt z\) 中的解析因子，得到
\[
  |r|^3 v(r\theta;x)
      =[t^4]\frac1{2|r|}\operatorname{Tr}\omega(Y(rtx;r\theta))
\]
的光滑延拓。因为实际二次型为实，\(p\mapsto-p\) 在复 Fourier 块上只作共轭，四次系数相等，故上式关于 \(r\) 为偶，减 \(v_*\) 后可提 \(r^2\)。对 \(n\) 用三角式也有同一偶性。紧球面上用有限组标架，再按 \(\partial_{p_i}=\theta_i\partial_r+r^{-1}(\text{球面一阶导})\) 求导，就有上述误差界。

## 3　带速率的格和

置 \(\rho_i=L_i/L,\ \rho_*=\prod_i\rho_i,\ \mathbb D=\operatorname{diag}(\rho_i^{-1})\)。在 \(A^{-1}\le\rho_i\le1\) 内，任意光滑周期函数 \(f\) 可在原点有 (1134) 那样的奇点。严格说，要求 \(f\) 在去原点的环面上光滑，\(b\) 在球面上光滑，\(g(x)=|x|^{-3}b(x/|x|)\)，\(f-g\) 在小球内的前三阶和零阶导数满足 \(O(|x|^{-1-j})\)。则存在对形状连续的泛函 \(\mathcal F_\rho(f)\)，使
\[
 \frac1V\sum_{p\ne0} f(p)
     =\frac{\mathbb E_{S^2}b}{2\pi^2}\log L+
                         \mathcal F_\rho(f)+O_{A,f}(L^{-2}) .        \tag{1135}
\]
右侧取**实际**形状，无需有固定比例极限。

用 (1111) 的截断 \(\chi\)，令 \(F=f-\chi g\)。取
\(Q_\rho=\mathbb D[-1/2,1/2]^3,\ a_\rho=|Q_\rho|,\ m_\rho(\theta)=1/(2\max_i\rho_i|\theta_i|)\)。
这里 \(m_\rho(\theta)\) 中的最大值取三个乘积 \(\rho_i|\theta_i|\)。则
\[
\begin{split}
 (2\pi)^3 \mathcal F_\rho(f)={}&\int_{(-\pi,\pi]^3}F(p)\,dp\\
 &+\sum_{k\in\mathbb Z^3\setminus0}
        \left(a_\rho g(\mathbb D k)
                  -\int_{\mathbb D k+Q_\rho}g(y)\,dy\right)\\
 &+\int_{S^2} b(\theta)\left[-\log(2\pi m_\rho(\theta))
                 +\int_0^\infty\frac{\chi(s)-{\bf1}_{s\le1}}s\,ds\right]
                                    d\sigma(\theta).
\end{split}                                                        \tag{1136}
\]
\(d\sigma\) 为未归一球面面积。证明时令 \(p=2\pi y/L\)。奇部的每格中心近似误差在此尺度由 \(C_A |k|^{-5}\) 控制，因为格中心对称，一次 Taylor 项积分为零，二阶导数的上界在带 \(\chi(2\pi |y|/L)\) 时也成立。故该级数绝对一致收敛，去掉各格误差中的截断只改变 \(|k|\gtrsim_A L\) 的尾，费用 \(O_A(L^{-2})\)。格积分合并后极坐标的径向下端是 \(m_\rho(\theta)\)，给出 (1135) 的对数和 (1136) 末行。

还需估计 \(F\) 的格心误差。记 \(\delta_i=2\pi/L_i,\ \delta=\max_i\delta_i\)，实际动量格中心小盒体积 \(w=\prod_i\delta_i\)。中心格被删去，其积分 \(O_A(\delta^2)\)。其余每格中心为 \(p\)，积分等于
\[
    w F(p)+w\sum_i\frac{\delta_i^2}{24}\partial_i^2 F(p)
                           +O_{A,f}(w\delta^3 |p|^{-4}) .
\]
极少数离原点最近的格也适用，因为在该格内距原点至少为格心距的一半。在边缘按环面坐标取导。余项合计 \(O_{A,f}(\delta^2)\)。若把二导的绝对值逐格相加会多出一个对数。应先把 \(w\sum_{p\ne0}\partial_i^2 F(p)\) 换回除中心格的积分，代价至多 \(C_{A,f}\delta\sum_{p\ne0}w |p|^{-4}=O_{A,f}(1)\)。其积分由散度定理只留中心格表面的 \(\partial_i F\)，面积 \(O(\delta^2)\)，一导 \(O_{A,f}(\delta^{-2})\)，合为 \(O_{A,f}(1)\)。因此全部二导仍只花 \(O_{A,f}(\delta^2)\)。这证明 (1135)。该证明也适用于 \(b=0\) 的可积余项本身。

## 4　四阶矩阵的速率

在 \(b_i\) 中把 \(u_i\) 换成相应的归一环面积分，得 \(b_i^\infty\)。该替换是 \(O_A(L^{-2})\)，因为 \(t_p(1-\ell_i/\ell)\) 的径向阶为 1，可用 (1135) 的 \(b=0\) 情形。令
\[
 \begin{split}
     \mathcal N_\rho^\infty(\zeta)&=\sum_i b_i^\infty|\zeta_i|^2+
                                     \mathcal F_\rho(n(\cdot;\zeta)),\\
     \mathcal B_\rho&= K_{\mathcal N_\rho^\infty}+
                                            \mathcal F_\rho(v(\cdot;x)),\\
     W_\rho(x)&=-C_{\rm Ad}\sum_i
         \rho_i\mathscr D(\rho_i/\rho_j,\rho_i/\rho_k)|x_i|^2 ,
 \end{split}
\]
其中 \(j,k\) 是 \(i\) 的另两轴。对任何固定慢簇，
\[
\begin{split}
 \frac{B_{4,E}}V={}&\frac{11 C_{\rm Ad}}{72\pi^2}\,E I_E\log L+
                       [\mathcal B_\rho]_E\\
 &+\rho_*^{-1}
    \left([W_\rho R_E W_\rho R_E W_\rho]_E
          -\tfrac12\{[W_\rho R_E^2 W_\rho]_E,[W_\rho]_E\}\right)
                   +O_{A,E,G}(L^{-2}).                              \tag{1137}
\end{split}
\]
确实 \(V_2/L=W_\rho+O_A(L^{-2})\) 由 [ASPECT (1058)](../small-shape72/ASPECT.md)。含一次 \(V_2\) 的项除以 \(V\) 后已是 \(O_A(L^{-2})\)。其余项由 (1135) 和 [BLOCK (1129)](BLOCK.md) 之后的簇内伸缩恒等式得到。故 [FINITE (20)](../spatial-anisotropy73/FINITE.md) 可取 \(\epsilon_{E,F}(L)=O_{E,F,G}(L^{-2})\)，仍保留真实谱的高阶截断费用。
