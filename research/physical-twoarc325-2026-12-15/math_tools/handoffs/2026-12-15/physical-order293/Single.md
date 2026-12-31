# 同一份原场的三路次序与整段平方范数

这里用 [Order 第 1 节](Order.md) 的三条路和 [Long 第 1 节](Long.md) 的管外记录 \(O\)。长度、横距、周期和普通四维基本 \(SU(2)\) Wilson 原律均不改。以下 \(X_1,X_2,X_3\) 为一步三路的**基本表示**，分别借道 \(-h,0,h'\)。同一步只抽一份管内场，三个 \(X_i\) 取自这同一份场。保留每条路和原横向接头的先后次序。

## 一　两条可直接读的原路

取
\[
 A=X_1X_2^{-1},\qquad B=X_3X_2^{-1},\qquad
 Y_+=X_1X_2^{-1}X_3,\qquad Y_-=X_3X_2^{-1}X_1 .
\]
从步首到步末，\(Y_+=ABX_2,\ Y_-=BAX_2\)。两条路在每根原边上的有向使用总数相同。置
\[
 M=\tfrac12(Y_++Y_-),\quad
 \phi=|M|^2=\tfrac12\operatorname{Tr}(MM^*),\quad
 L=1-\phi .
\]
用四元数 \(AB-BA=2\operatorname{Im}A\times\operatorname{Im}B\) 得
\[
 \boxed{\quad
 L=\tfrac14 |Y_+-Y_-|^2
   =|\operatorname{Im}A\times\operatorname{Im}B|^2
   =\tfrac12(1-\operatorname{Re}(ABA^{-1}B^{-1})) .
 \quad}                                                        \tag{S1}
\]
无须测量规范标架或轴方向。右端只含一只可缩闭词的基本半迹。对交换群乃至任意组同时对角的带电传输，\(Y_+=Y_-\) 逐场成立。任意相位协方差都不改这个等式。

各步 \(a\) 独立选用一枚公平币，记 \(Y_{\boldsymbol\sigma}\) 为整段实际原路的有序积。给出**所有原键**后再对币取平均。四元数的范数可乘，故
\[
 \begin{split}
 \left|E_{\boldsymbol\sigma}Y_{\boldsymbol\sigma}\right|^2
   &=\left|\prod_a^{\rm ord}M_a\right|^2
     =\prod_a\phi_a
     =4^{-k}\sum_{\boldsymbol\sigma,\boldsymbol\tau}
           \operatorname{Re}(Y_{\boldsymbol\sigma}Y_{\boldsymbol\tau}^{-1}),\\
 E_{\boldsymbol\sigma}|Y_{\boldsymbol\sigma}|^2&=1 .
 \end{split}                                                     \tag{S2}
\]
每项是同一原场上的闭路，即使整段绕满一周亦然。端点间可插入两种次序共用的实际单位四元数接路。式中没有条件副本、随机除数或中途总自旋投影。干涉由逐步选择次序产生。若整段只抛一枚币，S2 的乘法通常失效。对给定 \(O\) 后的读数，严格有
\[
 E\left[\prod_a\phi_a\mid O\right]=\prod_a E[\phi_a\mid O]
\]
因为各纵步的活动键没有共面。本页只用每一纵步一次。先按 \(O\) 对 \(Y_\pm\) 本身取均值再做 S1 会改变试验。

## 二　每一份管外记录都能检验的上端

只放开 \(X_1,X_3\) 的两根纵键，给其余原场。两键相隔 \(h+h'\ge2\)，无共面，连同不同纵步的这类键也彼此无共面。此时 \(A,B\) 独立，每个都是三球上密度正比于 \(e^{t w\cdot q}\) 的单位四元数，\(0\le t\le6\beta,\ |w|=1\)。这是逐键以原来六张面取钉，再对已知首尾接路作左右等距变换。

记
\[
 \alpha(t)=I_2(t)/(t I_1(t)),\quad \alpha(0)=1/4,\quad
 \alpha_*=\alpha(6\beta) .
\]
沿 \(w\) 的坐标 \(x\) 密度正比于 \(\sqrt{1-x^2}e^{tx}\)。分部得
\(E(1-x^2)=3Ex/t=3\alpha(t)\)，其中 \(Ex=I_2(t)/I_1(t)\) 见 [Shared C3](Shared.md)。关于 \(x\) 的正负配对后，\(|x|\) 的权正比于 \(\sqrt{1-x^2}\cosh(t|x|)\)，随 \(t\) 按单调似然比往大处移动。因此 \(\alpha(t)\) 递减，纵向二次矩 \(1-3\alpha(t)\ge\alpha(t)\)。四元数二次矩矩阵下界为 \(\alpha_* I_4\)。虚部的两个二次矩矩阵 \(U,V\) 都满足同样的三维下界。S1 给
\[
 E[L\mid\text{其余键}]=\operatorname{Tr}U\operatorname{Tr}V-\operatorname{Tr}(UV)
       \ge 6\alpha_*^2 .
\]
上式的双线性型在两只半正定输入上非负，分别减去 \(\alpha_*I_3\) 即得。又 \(\phi\ge(\operatorname{Re}A)^2\)。由条件期望的塔性质，所有 \(O\) 的连续条件核版本均有
\[
 \boxed{\qquad
 \alpha_*\ \le E[\phi\mid O]\ \le 1-6\alpha_*^2,\qquad
 E[\prod_a\phi_a\mid O]\le(1-6\alpha_*^2)^k .
 \qquad}                                                         \tag{S3}
\]
\(\alpha_*\sim1/(6\beta)\) 只需 \(Ex\to1\)。在固定 \(\beta\) 上，S3 的上界可逐步检查。沿所有原键取平均后，任意一根新纵步至少再损失这个比例。即使对给定 \(O\) 可测地选横距，S3 仍成立。以下尖锐系数用事先确定的几何。

## 三　任意整段的首项

令 \(J_1,J_2\) 为 \(A,B\) 的有向边流，沿第一横轴的一排 \(h,h'\) 张单位面各给一个带符号填面。记
\[
 C_{ij}=\langle J_i,G_4 J_j\rangle,\quad
 G_4=(8I-\operatorname{Adj}_{\mathbb Z^4})^{-1},\quad
 \lambda(h,h')=6\det(C)/\beta^2,\quad \epsilon=n^{-1/16}.
\]
这里 \(G_4\) 按原边方向逐分量作用。设 \(I\) 为一周内任意预定纵步子集，允许每步分别选 \(1\le h_a,h'_a\le m=\lfloor n^{3/4}\rfloor\)，\(n=\lfloor\beta^{1/12}\rfloor\)。所有周期至少 \(16(n+2)\)。则
\[
 \boxed{\quad
 \log E\prod_{a\in I}\phi_a
        =-\left(\sum_{a\in I}\lambda(h_a,h'_a)\right)(1+O(\epsilon)).
 \quad}                                                         \tag{S4}
\]
若固定同一对横距，记 \(V_k=E\prod_{a=0}^{k-1}\phi_a\)，\(V_0=1\)。纵周期 \(N\) 偶时，
\[
 \boxed{\quad \log(V_{k+1}/V_k)=-\lambda(h,h')(1+O(\epsilon))
                  \qquad (k\ge0,\ k+4<N/2) .\quad}                \tag{S5}
\]
\(k\) 可取奇数。S4–5 对原律积分，包含原管外场的平均。S3 没有把四维首项断言给每一份近处记录。下节使用较远的辅助条件只是对这个原积分分组，最终保留 S2 与其给 \(O\) 后的同一份读数。

写 \(d_1=h,d_2=h'\)，\(D_0=\operatorname{diag}(\sqrt h,\sqrt{h'})\)。有
\[
             I_2/8\ \preceq\ D_0^{-1} C D_0^{-1}\ \preceq\ I_2 .
                                                                    \tag{S6}
\]
下端由 \(G_4\ge I/16\) 及两个闭词互不重合的 \(2h,2h'\) 根横向边得到。上端因 \(J_i=d^*\sigma_i\)，两条面带的二链 \(\sigma_i\) 不交，\(dG_4d^*\) 的 Fourier 乘子为正交投影。对 \(h,h'\to\infty\)，还有
\[
 C_{11}=h/3+O(1),\qquad C_{22}=h'/3+O(1),\qquad C_{12}=O(1),
 \qquad \lambda(h,h')=\frac{2hh'}{3\beta^2}
                    \left(1+O(h^{-1}+{h'}^{-1})\right).           \tag{S7}
\]
确实，令 \(\Gamma(r)\) 是两张同向 \(xy\) 面沿 \(y\) 相差 \(r\) 的协方差。其 Fourier 乘子是
\((q_x+q_y)/\sum_i q_i\)，\(q_i=2-2\cos p_i\)。[Joint A6](../physical-tube288/Joint.md) 的二阶差分界给 \(|\Gamma(r)|\le C(1+|r|)^{-4}\)。沿 \(y\) 求和即固定 \(p_y=0\)，由其余三轴对称得 \(1/3\)。截有限面带只损失 \(O(\sum |r\Gamma(r)|)\)。相邻两带交叉项的绝对值也由此和控制。单面则 \(\Gamma(0)=1/2\)。如果只取一对固定小环，S1 的首项亦能由上游 [Joint A13](../physical-tube288/Joint.md) 的交换子矩直接得到。增长的横距和整段指数误差需要下面的估计。

## 四　可同时付费的四维小盒估计

对每个测试步，把步首移为原点，取四维盒 \([-3n,3n]^4\)。若一组这样的盒彼此相距至少两格，给出除各盒内两端都在盒中的原键之外的原场，记为 \(\mathcal E\)。不同盒的内部在给 \(\mathcal E\) 后独立。以下常数对盒数和各横距一致。

在一盒内从原点用坐标树，先走 \(x\)，再走 \(y\)，再走其余两轴。每条正边 \(e=(z,z')\) 的规化值记 \(V_e=T_zU_eT_{z'}^{-1}\)。两只闭词 \(A,B\) 各恰为一根树外纵键的 \(V_e\)。定义
\[
 W=\max\left\{\max_e\sqrt{\beta/n}\,|V_e-1|,\
        \sqrt{\beta/h}\,|A-1|,\ \sqrt{\beta/h'}\,|B-1|\right\},\quad
 \rho=1/64,\qquad F=\{E[W^8\mid\mathcal E]>n^{8\rho}\}.
\]
对任意指定的 \(b\) 个盒有
\[
      \Pr(\text{这些盒全在 }F)\le p^b,\qquad p=e^{-c n^{2\rho}} .   \tag{S8}
\]
每个树圈由至多三只宽一、长至多 \(6n\) 的坐标矩形的共轭积给出。两只特选圈直接用自身长度。各盒选一只矩形，按宽一方向分组，同组不同盒支撑不交。[Twist S5](../physical-tube288/Twist.md) 的归一列正交，故分组 Hölder 后对各盒内至多 \(C n^4\) 个选择求和，有 \(E\exp(c_0\sum W^2)\le(Cn^4)^b\)。跨缝按该文第 3.3 节。令 \(Z=c_0^{1/2}W\)，\(\psi(t)=\exp((81+t)^{1/4})\) 在 \(t\ge0\) 凸，故
\[
 e^{(E[Z^8\mid\mathcal E])^{1/4}}
     \le E[\psi(Z^8)\mid\mathcal E]\le e^3 E[e^{Z^2}\mid\mathcal E].
\]
用盒内条件独立把右侧的乘积并入同一条件平均即可证明 S8。特别是每盒的 \(F\) 对同一份 \(\mathcal E\) 可测。

在 \(F^c\) 上，写 \(Y_i=\sqrt{\beta/d_i}\operatorname{Im}V_{e_i}\) 为两只归一化虚向量，\(M_0=D_0^{-1} C D_0^{-1}\)。我们证明
\[
 E[|Y_1\times Y_2|^2\mid\mathcal E]
             =6\det M_0+O(n^{-1/16}),\qquad
 E[L^2\mid\mathcal E]\le C(hh'/\beta^2)^2 n^{8\rho}.              \tag{S9}
\]
第二式由 \(W^8\) 直接得到。第一式只需分部至四阶，下面给所有随横距增长的费用。

沿用 [Joint A6–11](../physical-tube288/Joint.md) 的格胞外差与左乘导数。对第 \(i\) 条面带 \(\sigma_i\)，取截断 \(\chi=1\) 于 \([-n,n]^4\)，支撑于 \([-2n,2n]^4\)，阶数 \(l\) 的差分为 \(O_l(n^{-l})\)。令
\[
 v=\chi(G_4*\sigma_i),\quad u=d^*v,\quad
 \psi_i=\sigma_i-\Delta v,\qquad \Delta=d^*d+dd^* .
\]
由 A6 的逐阶差分界逐面求和，
\[
 \|u\|_1\le C d_i n,\quad
 \|du\|_1\le C d_i\log(2n),\quad
 \|d^*\psi_i\|_1\le C d_i/n,\quad
 \langle J_l,u\rangle=C_{li}.                                   \tag{S10}
\]
末个一范只需壳层上 \(O(d_i n^{-5})\) 的逐边上界。两只读数及其邻边均在截断为一的内部。写 \(A_e'=\sqrt\beta\operatorname{Im}V_e\)，则 \(A'(J_i)=\sqrt{d_i}Y_i\)，且 \(J_i=d^*d u+d^*\psi_i\)。所以边界误差可直接配 \(A'\) 与 \(d^*\psi_i\)。归一后逐场不超过
\[
                     C\sqrt{d_i/n}\, W .                         \tag{S11}
\]
该步不把固定盒的未知常数用于增长几何。

给单位纯虚颜色 \(c\)，在原正边 \(e=(z,z')\) 作左乘向量场 \(Z\)，其系数为 \(u_e T_z^{-1}cT_z/\sqrt{d_i}\)。支撑在盒内部，系数对其自身边的导数只用一条无重边树路。故
\(|\operatorname{div}Z|\le C\sqrt{d_i}n\)。写 \(\mathcal S=\sum_p(1-\operatorname{Re}U_p)\)。对每一面冻结当前树框架读方向导数，前缀共轭与恒等之差至多 \(C\sqrt{n/\beta}\,W\)。面虚部与一次展开之差至多 \(C(n/\beta)W^2\)。使用 S10 和 S11 得逐场界
\[
 \left|\sqrt\beta Z\mathcal S-Y_i^c\right|
 \le C\sqrt{d_i/n}\,W+C\sqrt{d_i}\,n^2 W^2/\sqrt\beta .            \tag{S12}
\]
具体地，面导数的每个插入项用 \(O(nW^2/\sqrt\beta)\) 替代为带符号的 \(dA'\) 配 \(c\)，再按 \(\|u\|_1/\sqrt{d_i}\) 求和。即得 \((dA')(du)/\sqrt{d_i}\)，剩余项为 S11。对第 \(l\) 条树圈直接微分其原有序词，在树规中所有前后缀只含一根非平凡边。由 S10，
\[
 \left|\beta^{-1/2}Z Y_l^b-\delta_{bc}(M_0)_{li}\right|
     \le C \frac{\|u\|_1}{\sqrt{d_i d_l}} |V_{e_l}-1|
     \le C\sqrt{d_i}\, n W/\sqrt\beta .                           \tag{S13}
\]
这一步已对原闭路的全部树段求导，不能只对剩下的规化纵键求导。

对 \(Y\) 的任意次数至多三的单项式 \(f\)，在给 \(\mathcal E\) 后的原 Gibbs 密度分部，
\[
 E[(\sqrt\beta Z\mathcal S) f\mid\mathcal E]
       =E[(Z f+f\operatorname{div}Z)/\sqrt\beta\mid\mathcal E].
\]
由 S12–13，\(d_i\le n^{3/4}\)、\(\sqrt\beta\ge n^6\)，在 \(F^c\) 有
\[
 E[Y_i^c f\mid\mathcal E]
       =\sum_l(M_0)_{il}E[\partial_{Y_l^c} f\mid\mathcal E]
           +O(n^{-1/8+4\rho}+n^{3/8+2+5\rho-6})
       =\sum_l(M_0)_{il} E[\partial_{Y_l^c} f\mid\mathcal E]
           +O(\epsilon).
\]
迭代至零次，S6 保证系数有界。对不同颜色 \(r\ne s\)，
\(E[(Y_1^rY_2^s-Y_1^sY_2^r)^2\mid\mathcal E]=2\det M_0+O(\epsilon)\)。
三项求和即得 S9。

## 五　整段指数与单步斜率

先证 S4 下端。取 \(\theta_a=E[L_a\mid O]\)。S8–9 的单盒原平均给
\(E\theta_a=\lambda_a(1+O(\epsilon))\)，记 \(\lambda_a=\lambda(h_a,h'_a)\)。由 [Twist S5](../physical-tube288/Twist.md) 单圈矩及 Cauchy，
\(E\theta_a^2\le E L_a^2\le C\lambda_a^2\)。S3 给 \(1-\theta_a\ge\alpha_*\)。因此
\[
 E\log(1-\theta_a)\ge-E\theta_a-C(1+|\log\alpha_*|)E\theta_a^2.
\]
在 \(\theta_a\le1/2\) 用二次余项，其余用 \(\alpha_*\) 即得。给 \(O\) 后用 S2 的条件乘法，取原平均用 Jensen，便得 S4 下端。没有把各步原场当成独立。

再证上端。以纵向循环距离不超过 \(6n+1\) 连边，贪心将 \(I\) 分为 \(b=12n+3\) 色，允许空组。每组盒间至少两格。用 Hölder，
\[
 E\prod_{a\in I}\phi_a\le
          \prod_{r=1}^b\left(E\prod_{a\in I_r}\phi_a^b\right)^{1/b}.
\]
对任一组给出第 4 节的 \(\mathcal E\)。好盒上用 \(0\le L_a\le1\) 及 S9，
\[
 E[\phi_a^b\mid\mathcal E]\le
   1-b E[L_a\mid\mathcal E]+\tbinom b2 E[L_a^2\mid\mathcal E]
       \le \exp[-b\lambda_a(1-C\epsilon)] .
\]
因为 \(b n^{8\rho}\max\lambda_a=o(\epsilon)\)。坏盒只用一。组内条件独立，将全部坏盒的代价按子集展开，用 S8 得额外乘积至多
\(\prod_{a\in I_r}(1+p(e^{b\lambda_a}-1))\)。取对数并除以 \(b\)，额外费用至多 \(C p\sum_{a\in I_r}\lambda_a\)。这就证明了任意原纵步集的 S4。

最后导出 S5。交换首末片并反向纵键时，\(Y_+,Y_-\) 互换后取逆。因此带插入 \(\phi\) 的标量核 \(\int w\phi\,dH\) 自伴。按 [Long L11–12](Long.md)，\(\log V_{2j}\) 离散凸。S4 的偶矩斜率夹逼给
\(V_{2j+2}/V_{2j}=\exp[-2\lambda(1+O(\epsilon))]\) 于 \(2j+2<N/2\)。
再令 \(d_j'=V_j-V_{j+1}\)。平移不变性和 \(0\le\phi\le1\) 给
\[
 d_j'-d_{j+1}'=
 E\!\left[(1-\phi_{-1})\prod_{a=0}^{j-1}\phi_a(1-\phi_j)\right]\ge0.
\]
对 \(k=2j,2j+1\)，用后面一整对的平均差
\((V_{2j+2}-V_{2j+4})/2\) 给 \(d_k'\) 下端，用前面一整对的平均差给上端。\(j=0\) 时以上端 \(d_0'=E L_0\) 代替。附近各 \(V\) 之比为 \(1+O(\lambda)\)，且 \(\lambda=o(\epsilon)\)。除以 \(V_k\) 后取对数即得 S5。此论证只用偶矩凸性，从未给插入核假定非负谱。

S1–5 量到的是同一原场上两条有序路径之间的差异。它一直保留首尾的真实规范协变性。每格都有一个次序选择，真实物理中性态谱仍需独立比较。[原稿 O3](Order.md) 的 \(192s_h^2s_{h'}^2\) 测量先做条件平均、再在共享颜色槽上改变次序的信号，与本页的 \(6\det(C)/\beta^2\) 可分别检验。

## 六　单份原场与给定管外记录后的集中

对 S4 的任意非空预定步集，记
\[
 M_*=\sum_{a\in I}\lambda_a,\quad \lambda_*=\max_{a\in I}\lambda_a,\qquad
 X=-\log\prod_{a\in I}\phi_a,\qquad
 X_O=-\log E\!\left[\prod_{a\in I}\phi_a\mid O\right].
\]
两个对数几乎处处有限。分别取 \(Z=X,X_O\)，均有
\[
 \boxed{\qquad
 E\left|\frac{Z}{M_*}-1\right|
       \le C\left(n^{-1/16}+n^{19/16}\frac{\lambda_*}{M_*}\right) .
 \qquad}                                                        \tag{S14}
\]
固定同一对横距时，第二项为 \(n^{19/16}/|I|\)。因此即使总损失 \(M_*\) 仍小，只要步数相对 \(n^{19/16}\) 趋于无穷，给近处全部管外原键后的典型对数与单份完整原场的典型对数，都由同一个四维系数决定。这里的相对误差以原律的一范计，仍允许稀有近处记录例外。

先给对数的期望上端。由 S3 证明的单键条件律，\(A\) 对 Haar 的条件密度上端为 \(C(1+\beta)^{3/2}\)。确实在峰值半径 \((1+t)^{-1/2}\) 内的球帽上，指数至多损失常数，Haar 质量至少 \(c(1+t)^{-3/2}\)。\(\phi\ge(\operatorname{Re}A)^2\)，故 \(E|\log\phi|^2\le C(1+\beta)^{3/2}\)，因为 Haar 下实部的密度有界。[Twist S5](../physical-tube288/Twist.md) 给 \(\Pr(L>1/2)\le C e^{-c\beta/m}\)，只需看 \(|A-1|\) 的尾。在这部分用 Cauchy，其余用 \(-\log(1-L)\le L+C L^2\)。按第 5 节的单步矩，得
\[
 E X_O\le E X\le M_*(1+C\epsilon).
\]
第一式为条件 Jensen。

取整数 \(p=\lfloor n^{-19/16}/\lambda_*\rfloor\)。S6 给 \(p\to\infty\)，并且 \(b p n^{8\rho}\lambda_*=O(\epsilon)\)。在第 5 节上端的分色 Hölder 中将 \(\phi_a\) 换为 \(\phi_a^p\)，此时好盒用 \(bp\) 次方，二项余项相对主项至多 \(Cbp n^{8\rho}\lambda_*\)。坏盒展开中的 \(e^{bp\lambda_a}-1\le C bp\lambda_a\)，故
\[
 E e^{-p X_O}\le E e^{-p X}\le \exp[-p M_*(1-C\epsilon)] .
\]
第一式用 \(x\mapsto x^p\) 的条件 Jensen。于是
\(\Pr(Z\le M_*(1-C\epsilon)-u)\le e^{-pu}\) 对 \(u\ge0\) 成立。积分得 \(E(M_*-Z)_+\le C\epsilon M_*+1/p\)，再用 \(E|Z-M_*|=E Z-M_*+2E(M_*-Z)_+\) 得 S14。此处没有要求各步的原场误差独立。
