# 给真实墙的单格室信息，整片同时加噪与局部平方

本页从分析侧给 [GG22](../physical-grid130/README.md) 的单边高斯建议出发。§1–6 给有限原格恒等式。§7 将持续正错位压成远离中片的必要条件。只用普通短圆，不以错位筛选后的律做条件分部积分。与 [WD33–36](../physical-ward130/README.md) 的交叉项有相同的原作用来源，这里在给墙和高斯观测以后解方程，所用函数空间和源不同。

## 1　一个格室和同一张高斯表

在 [CX88–89](../physical-cone126/TUBES.md) 的普通四维基本表示 \(SU(2)\) Wilson 圆 \(\rho\) 中，给定两堵短墙 \(W\)，两张时间端片合记 \(E\)，中片记作 \(M\)。不重计交线。时间端片到中片的距离都是 \(d\) 个实际格步。底为积概率 Haar，原作用按 \(S=-\beta\sum_p {\rm Re}\,P_p\) 记，\(P_p\) 为按原向沿基本面一周的单位四元数。常数项无关。各格周长至少四。\(M\) 可一次取尽全部中片原边，也可将其分成不交批，每次把以前各批实值加入已知表 \(A\)。单批时 \(A=W\)。以下 \(D\) 是当前批，\(x_i\in S^3\) 是其中的边，不给任何其余原边，除非明确列入 \(A\) 或 \(E\)。

一次独立抽 \(u\) 均匀于 \((0,1)\)，\(a=\pm\sqrt u,\ b=\pm\sqrt{1-u}\) 两号独立公平。当前整批用同一个 \(a,b\)，各边有独立标准四维高斯 \(Z_i\)，全表独立于原场。写
\[
 Y_i=a x_i+b Z_i,\quad d_i=b x_i-aZ_i,\quad v_i=aY_i,\quad
 H=(A,a,b,Y),\qquad x_i=v_i+b d_i .
\]
左乘三个虚单位四元数给出三条单位切向量，边梯度视作环境四维向量。用全部六钉的原力 \(F_i=-\nabla_i S\)，令
\[
 R_i=F_i-3x_i+(x_i\cdot d_i)d_i+\tfrac12|d_i|^2v_i,\qquad
 R=(R_i)_{i\in D}.
 \tag{PS1}
\]
这里的 \(d_i\) 是四维向量，与整数 \(d\) 分开。则用自然对数有
\[
 \boxed{\displaystyle
  2I_\rho(M:E\mid W)
   =\sum_{\text{批 }D}\mathbb E\,
        \|\mathbb E[R\mid H,E]-\mathbb E[R\mid H]\|^2 .}           \tag{PS2}
\]
PS2 对输入无中心化与量纲要求，不需要标签。若仅有一批，右边只读一张增广表，保留全部中片交互。各批公式分别取自己的期望，不将后验改成其它批次的后验。

### 1.1　核实两个精度端点

给 \(H\) 的真后验，是所有未读边上以
\[
 S_H=S-\frac{a}{b^2}\sum_{i\in D}Y_i\cdot x_i                  \tag{PS3}
\]
为作用的概率。给 \(E\) 后做同样的限制。\(b\ne0\) 时，当前边的条件分部积分给
\[
 \mathbb E\,[b^2(F_i-3x_i)+\Pi_{x_i^\perp}v_i\mid H,E]=0 .
\]
这里 \( \Delta x_i=-3x_i\)，且 \(\Pi_{x_i^\perp}\) 是切向投影。逐点代入 \(|x_i|=1,\ b d_i=x_i-v_i\) 得
\[
 b^2 R_i=x_i-\tfrac{3-|v_i|^2}{2}v_i+
          b^2(F_i-3x_i)+\Pi_{x_i^\perp}v_i .                     \tag{PS4}
\]
同式可去掉 \(E\)。所以两种 \(x_i\) 后验均值之差除以 \(b^2\)，恰为两种 \(R_i\) 后验均值之差。

为完整起见，对 \(X=(x_i)_{i\in D}\) 取 \(Y_\lambda=\sqrt\lambda X+Z\)，先给 \(A\)，再给 \(A,E\)。固定 \(\lambda>0\) 和先验，密度 \(p_\lambda\) 与后验均值 \(m_\lambda\) 满足
\[
 \partial_\lambda p_\lambda
  =-\operatorname{div}(p_\lambda m_\lambda)/(2\sqrt\lambda),
 \qquad \nabla\log p_\lambda=\sqrt\lambda m_\lambda-Y_\lambda .
\]
故高斯输出微分熵的导数为
\(\tfrac12(\mathbb E|X|^2-\mathbb E|m_\lambda|^2)\)。
固定格上输入有界，正紧精度窗可直接在高斯卷积下求导并分部。两式相减并用塔性质得
\[
 2\,\partial_\lambda I(Y_\lambda:E\mid A)
  =\mathbb E\|\mathbb E[X\mid A,E,Y_\lambda]
                     -\mathbb E[X\mid A,Y_\lambda]\|^2 .
\]
零精度时信息为零，极限可由对纯高斯的 KL 上界 \(\lambda\mathbb E|X|^2/2\) 取到。在无限精度端，\(Y_\lambda/\sqrt\lambda\to X\) 依概率。数据加工给信息上端。反向对 \((A,E,Y_\lambda/\sqrt\lambda)\) 及给 \(A\) 独立重接的对应律同取弱极限，两者用同一个加噪核，KL 下半连续即得下端。也可取任意精度递增的有限分割。固定格上原密度正且有界，原信息有限。

代入 \(\lambda=u/(1-u)\)，有 \(d\lambda=du/b^4\)。已知符号不改变观测通道。PS4 在平方后恰消去 \(b^{-4}\)。PS1 在原样本表示中满足 \(|R_i|\le 6\beta+C(1+|Z_i|^3)\)，故两端都不需要截断费。最后用条件信息链式即得 PS2。不能把 \(u=1\) 直接代入 PS3，也没有在物理极限中先令 \(u\uparrow1\)。

## 2　不需要条件配分函数的试探

给 \(H\) 的内积、期望、范数分别记 \(\langle\cdot,\cdot\rangle_H,\mathbb E_H,\|\cdot\|_H\)。在未给定的所有边 \(i\notin A\) 上置
\[
  L_i=\nabla_i^*\nabla_i=-\Delta_i+\nabla_i S_H\cdot\nabla_i,
 \qquad L_\chi=\sum_i\chi_i L_i,\qquad L=L_1 .
\]
下标 \(\chi\) 为给定 \(H\) 后的固定实数表，可以依赖 \(H\)。\(L_1\) 在此表示全一权。作用于向量逐分量计算，各输出平方求和。\(L_{\chi^2}\) 指权重逐项平方，通常不同于 \(L_\chi^2\)。

对任意光滑向量函数 \(G\) 及只读 \(H\) 的 \(\phi\)，只要 \(\chi=1\) 于 \(E\)，有
\[
 \|\mathbb E_H[R\mid E]-\mathbb E_H R\|_H^2
       \le \|R-\phi-L_{1-\chi}G\|_H^2 .                           \tag{PS5}
\]
确实给定 \(E\) 后仍可对所有 \(i\notin A\cup E\) 作分部积分。即使 \(G\) 读取 \(E\)，右侧残差的条件均值仍是 \(\mathbb E_H[R\mid E]-\phi\)。取 \(\phi=\mathbb E_H R\) 最优。取 \(\chi=1_E\)，再给 \(H,E\) 解 Poisson 方程，固定格上 PS5 的下确界就是左侧。紧连通乘积流形上密度光滑且严格正，普通 Poincaré 不等式按密度上下端比较，在去常数子空间有唯一均值零弱解，椭圆正则性给光滑解。所有解可取可测版本，例如先在任意远离 \(b=0\)、\(|Y|\) 有界的紧窗中用可数 Galerkin 近似，再穷尽参数。没有声称这种逆的常数在物理限中有界。

**无分母的导数。** 记 \(D_{ir}\) 为左乘的三条单位导数，\(r=1,2,3\)。对 \(i\in D\) 定义
\[
 \mathcal S_{ir}
   = b(D_{ir}-D_{ir}S)-a(D_{ir}x_i)\cdot(\partial_{Z_i}-Z_i).
\]
式中 \(D_{ir}S\) 表示乘子。对 \(i\notin D\) 只取 \(D_{ir}-D_{ir}S\)。在原场和独立高斯的乘积律中这是加权散度，当前边的联合速度保持 \(Y_i\) 严格不变。对 \(i\notin A\cup E\)，每个 \(\mathcal S_{ir}V_{ir}\) 均给 \(H,E\) 条件均值零。原场表上可复核
\[
 b\sum_r \mathcal S_{ir}(D_{ir}x_i)
     =b^2(F_i-3x_i)+\Pi_{x_i^\perp}v_i .
\]
给 \(H\) 后坐标 \(Z_i=(Y_i-a x_i)/b\)，故 \(i\in D\) 的 \(\mathcal S_{ir}\) 在此坐标中等于 \(b(D_{ir}-D_{ir}S_H)\)。在 PS5 用 \(G=b^2G_0\)，其中 \(G_0\) 是原边、\(a,b,Y\) 的多项式，导数中固定 \(Y\)，会清除 PS3 中的所有除法。也可直接用任意多项式散度替代 \(L_{1-\chi}G\)。固定 \(\phi\) 也用 \(H\) 的多项式时，整个平方的离线积分只用原场矩。因为高斯均值按配对取，符号消奇次，且
\[
               \mathbb E a^{2l} b^{2j}=l!j!/(l+j+1)! .
\]
若两种边的得分尺度用混，遗漏 \(b\) 或固定 \(Z\) 求后验导数，这个试探会改变。多项式化没有自动给出真实 Wilson 高阶矩的上端。

## 3　试函数的精确分解

在自由原边的共面图上，令 \(\mathcal S_D\) 为 \(D\) 连同所有共面邻边，扣掉 \(A\)。由 PS1，在 \(H\) 给定后 \(R\) 的依赖只在 \(\mathcal S_D\)。令 \(\chi=0\) 于 \(\mathcal S_D\)，\(\chi=1\) 于 \(E\)。给定 \(H\) 后可设
\[
 r=R-\phi,\qquad U=r-LG,\qquad
 Q_{ij}=\langle L_iG,L_jG\rangle_H .
\]
对 \(\chi\) 和 \(G\) 逐对展开，可得
\[
 \begin{split}
 \|L_\chi G\|_H^2
   &=\langle L_{\chi^2}G, LG\rangle_H
                 -\sum_{i<j}(\chi_i-\chi_j)^2 Q_{ij},\\
 \boxed{\displaystyle
 \|r-L_{1-\chi}G\|_H^2
   =\|U\|_H^2+\langle L_{2\chi-\chi^2}G,U\rangle_H
                 -\sum_{i<j}(\chi_i-\chi_j)^2 Q_{ij}.}             \tag{PS6}
 \end{split}
\]
第二式用 \(\langle L_{\chi^2}G,r\rangle_H=0\)。在任意试探中，不能只保留无权残差的平方而删去混合项。若 \(\phi=\mathbb E_H R,\ LG=r\)，把此解记作 \(G_H\)。PS5–6 给
\[
 \boxed{\displaystyle
   \|\mathbb E_H[R\mid E]-\mathbb E_H R\|_H^2
       \le\inf_{\chi}\|L_\chi G_H\|_H^2
       =\inf_\chi\left[-\sum_{i<j}(\chi_i-\chi_j)^2 Q_{ij}\right].}
                                                                    \tag{PS7}
\]
取下确界时仅固定两组边的值。虽然每个 \(-Q_{ij}\) 可有正负，整个式子在该仿射空间非负。若用所有实表，数值上为将 \(\sum_{i\in E}L_iG_H\) 投到自由层 \(L_jG_H\) 的张成空间后取剩余平方。可用奇异 Gram，不必假定满秩。

### 3.1　异边的精确符号

对 \(i\ne j\)，两次分部积分给
\[
 Q_{ij}=\mathbb E_H\Big[\|\nabla_j\nabla_i G\|_{\rm HS}^2
       +\sum_\alpha (\nabla_i\nabla_j S)
                        (\nabla_iG^\alpha,\nabla_jG^\alpha)\Big].    \tag{PS8}
\]
先把 \(L_i\) 的一个导数移给 \(L_jG\)，交换两种边导数，再移去 \(L_j\)。不同球上的标架相互独立，无 Ricci 对角项。PS3 的观测势在异边 Hessian 中恒为零。每个共面项的算子范数至多 \(\beta\)，直接对两处单位四元数因子微分并用乘法等距即可，逆向边同样成立。基本面没有自交，两条不同边至多共一个面。非共面项只有非负的混合导数平方，在 PS6 中带负号。PS8 正是 [WD33](../physical-ward130/README.md) 的异边部分，未使用未钉圆的 Poisson 逆，更没有对条件域沿用其谱隙。

## 4　沿时间分层，只在实际过渡段计费

令当前格室中片为零时。取各原边中点的时间坐标，用到零时的整圆距离 \(t_i\) 表示，单位为格步，时间边在半整数处。取两整数 \(1\le j_0<j_1\le d\)。每个整数 \(k=j_0,\ldots,j_1-1\) 选增量 \(z_k\) 使总和为一，令 \(\chi(t)\) 从 \(j_0\) 的零值开始逐层累积，到 \(j_1\) 为一，区间内线性插值，两侧常数延拓。允许负增量，\(\chi_i=\chi(t_i)\)。所有中片源及其共面邻边确实在零区。

将每个时间面按其两张空间边到中片的整数距离 \(k,k+1\) 归入层 \(k\)。本页的圆偶长。两臂同层合并。纯空间面上权重差恒为零。给一个时间面，其上下空间边记作 \(i,j\)，两根时间边为 \(v,v'\)。置
\[
 d_k(i,j)=1,\qquad
 d_k(i,v)=d_k(i,v')=d_k(j,v)=d_k(j,v')=1/4,\qquad
 d_k(v,v')=0 .
\]
以上是相对斜率平方。对边对 \(i,j\) 记
\(B_{ij}=-\mathbb E_H\sum_\alpha
 (\nabla_i\nabla_j S)(\nabla_iG_H^\alpha,\nabla_jG_H^\alpha)\)，
将给定边的梯度视为零。令
\[
 \begin{split}
 D_k&=\sum_{p\text{ 在层 }k}\sum_{\{i,j\}\subset p} d_k(i,j)\,B_{ij},\\
 N(z)&=\sum_{i<j}(\chi_i-\chi_j)^2
                   \mathbb E_H\|\nabla_i\nabla_j G_H\|_{\rm HS}^2 .
 \end{split}
\]
于是
\[
 \boxed{\displaystyle
 \|\mathbb E_H[R\mid E]-\mathbb E_H R\|_H^2
 \le\sum_k z_k^2 D_k-N(z),\qquad D_k\ge N(1_k)\ge0 .}           \tag{PS9}
\]
第一式右端恰为 \(\|L_\chi G_H\|_H^2\)，第二式代入阶梯权即可。\(N(1_k)\) 是跨过该段或在该段内的**所有**异边混合导数的费用。若 \(z_k\ge0\)，因两个中点之间的逐段权重差同号，
\(N(z)\ge\sum_k z_k^2 N(1_k)\)。取
\[
 C_k=D_k-N(1_k)=\|L_{\chi^{(k)}}G_H\|_H^2,\qquad
             \chi^{(k)} \text{ 只在第 } k\text{ 段有斜率一}.
\]
可直接按每个 \(H\) 取
\[
 \|\mathbb E_H[R\mid E]-\mathbb E_H R\|_H^2
             \le \left(\sum_k C_k^{-1}\right)^{-1}
             \le \left(\sum_k D_k^{-1}\right)^{-1}.              \tag{PS10}
\]
某项为零时对应右端为零。确实当全正时按倒数归一选 \(z_k\)。PS10 还允许先对 \(C_k\) 或 \(D_k\) 作统一的正上代。直接使用 PS7 可保留不同层间的全部抵消。

### 4.1　一张和两张空间片的原几何常数

记 \(A_i=\mathbb E_H\|\nabla_iG_H\|_{\rm HS}^2\)。每个共面项有 \(B_{ij}\le\beta(A_i+A_j)/2\)。一根空间边在一个相邻时间段属于一张时间面，系数和为 \(1+1/4+1/4=3/2\)。一根时间边属于六张时间面，每面计两次 \(1/4\)，反侧时间边费用为零，系数和为三。因此
\[
 D_k\le \tfrac{3\beta}{2}\mathcal E_k,\qquad
 \mathcal E_k=
 \tfrac12\sum_{i\text{ 空间},\ t_i=k,k+1} A_i+
 \sum_{i\text{ 时间},\ t_i=k+1/2} A_i .                           \tag{PS11}
\]
空间片在两段之间各付一半，所有边只按实际位置计。利用给定的墙，可把这个上端进一步限到同一格室。

### 4.2　同一个后验，梯度只收格室内部

设 \(\mathcal R\) 为两端之间、两墙之内的所有内部自由边，不含 \(W,E\)，面分割与 CX89 一致。对任一 \(i\in\mathcal R\)，每根与之共面的原边都在 \(\mathcal R\cup W\cup E\)。\(D\) 与 \(\mathcal S_D\) 的自由边都在 \(\mathcal R\)，此处 \(d\ge2\)。对内部边仍用 §4 的权。在 \(E\) 上与**其余全部外部边**取一。于是所有斜率都在 \(\mathcal R\cup E\) 内，外侧的时间面权差为零。实际使用 \(j_1\le d-1\) 时，PS11 只收 \(\mathcal R\) 的梯度。由于 \(W\) 已给，沿墙的固定边不参与 PS8，内外部没有遗漏的自由边共面项。\(G_H\) 仍是整只普通圆、给 \(H\) 的解。不能把内部当成又给定 \(E\) 后的解，否则 \(r\) 一般没有条件零均值。

对任何 \(1\le j_0<j_1\le d-1\)，\(k_*=j_1-j_0\)，PS2 给
\[
 \boxed{\displaystyle
  2 I_\rho(M:E\mid W)\ \le\
  \frac{3\beta}{2}\sum_{\text{批 }D}\mathbb E
                  \left(\sum_{k=j_0}^{j_1-1}\mathcal E_k^{-1}\right)^{-1}
   \ \le\ \frac{3\beta}{2k_*^2}
        \sum_{\text{批 }D}\mathbb E\sum_{k=j_0}^{j_1-1}\mathcal E_k .} \tag{PS12}
\]
此处及以下的层量取格室内部的版本。若要 \(j_1=d\)，只需加端片一半的权。各式先对 \(H\) 条件计算，可以作非负扩展积分。有限格上亦可先限 \(u\) 远离一及 \(|Y|\) 有界，最后取穷尽。实测若只掌握部分 \(u\) 的预算，其余可用 PS5 的零试探付清。对固定的光滑试表使用 PS6 也可在 PS9–11 留下残差后再优化；没有对近似解直接断言每个 \(D_k\) 仍非负。

## 5　有限热流，不用逆谱的最小根

下面使用与 PS3 完全相同的条件 \(H\)。取 \(r=R-\mathbb E_H R\)，设 \(u_t=e^{-tL}r\)，\(G=\int_0^t u_v\,dv\)，则 \(U=u_t\)。参数 \(t\) 是辅助热流时长，绝非原时间圆的周长。各式在固定条件下演算。

### 5.1　先给一个没有初始梯度的传播界

对边 \(i\) 写 \(\ell_i=(t_i-1)_+\)，取 \(\omega_i=\sinh(\alpha\ell_i)\)，\(0<\alpha\le1\)。设
\[
  D(v)=\sum_i\|\nabla_i u_v\|_H^2,\qquad
  B(v)=\sum_i\omega_i^2\|\nabla_i u_v\|_H^2 .
\]
有 \(B(0)=0\)，因为 \(r\) 只触及 \(\mathcal S_D\)，并且 \(\int_0^t D(v)\,dv\le\|r\|_H^2/2\)。在 PS6 第一式取 \(u_v,\omega\)，直接对 \(B\) 求导，得
\[
 \begin{split}
 B'(v)&=-2\langle L_{\omega^2}u_v,Lu_v\rangle_H\\
      &=-2\|L_\omega u_v\|_H^2-
           2\sum_{i<j}(\omega_i-\omega_j)^2
                                   \langle L_iu_v,L_ju_v\rangle_H .
 \end{split}
 \tag{PS13}
\]
由 \(\cosh^2\) 凸性与积分 Cauchy，
\[
 (\omega_i-\omega_j)^2
 \le\alpha^2(t_i-t_j)^2
             [1+(\omega_i^2+\omega_j^2)/2] .
\]
在共面边上 \(|t_i-t_j|\le1\)，所以 \(\cosh(\alpha\ell_j)\le e^\alpha\cosh(\alpha\ell_i)\)。用 PS8、\(2xy\le x^2+y^2\)，每行计 \(\sum_{j\sim i}(t_i-t_j)^2\le 3\)，得
\[
 B'(v)\le A(B(v)+D(v)),\qquad
 A=\tfrac32(1+e^{2\alpha})\beta\alpha^2 .
\]
从而只对 \(i\) 满足 \(t_i\ge1+\ell\) 的边求和，有
\[
 \boxed{\displaystyle
 \sum_{t_i\ge1+\ell}\|\nabla_i u_v\|_H^2
     \le \frac{A e^{Av}}{2\sinh^2(\alpha\ell)}\|r\|_H^2 .}          \tag{PS14}
\]
估计从零权开始，所有单边对角项都留在平方里。没有对后验钉强度 \(aY_i/b^2\) 或 \(\nabla_i R\) 取上确界。后者在给定 \(H\) 后求导尤其危险。

### 5.2　只有远端代价的低频门槛

为使用 PS14，\(\chi\) 取 §4 的整圆等斜率版本，不在外部提早升至一。令 \(j_0=1+\ell,\ j_1=d,\ k_*=d-j_0\)，其中 \(\ell,k_*\) 都是正整数。由 PS6 的混合项和 PS11，
\[
 \begin{split}
 \|R-\mathbb E_H R-L_{1-\chi}G\|_H^2
   &\le\|u_t\|_H^2+
       \|\mathbf1_{t_i\ge j_0}\nabla G\|_H
       \|\mathbf1_{t_i\ge j_0}\nabla u_t\|_H\\
   &\quad+\frac{3\beta}{2k_*^2}
                    \|\mathbf1_{t_i\ge j_0}\nabla G\|_H^2 .
 \end{split}
\]
混合项用 \(0\le2\chi-\chi^2\le1\)。每个右端梯度按 PS14 计，\(G\) 的梯度再乘 \(t\)。因此对任意 \(\Lambda>0\)，有
\[
 \boxed{\begin{split}
 \|\mathbb E_H[R\mid E]-\mathbb E_HR\|_H^2
 &\le \|1_{(0,\Lambda]}(L)r\|_H^2+\epsilon_*\|r\|_H^2,\\
 \epsilon_*&=
     e^{-2t\Lambda}
     +\frac{At e^{At}}{2\sinh^2(\alpha\ell)}
                           \left(1+\frac{3\beta t}{2k_*^2}\right).
 \end{split}}                                                     \tag{PS15}
\]
常数空间由 \(r\) 去掉。第一项只看投影到实际低频窗的平方，低于窗口的特征值不再按倒数放大。若用真热流平方 \(\|e^{-tL}r\|_H^2\) 代第一项，可从 \(\epsilon_*\) 删掉 \(e^{-2t\Lambda}\)。此热流平方还等于一次平稳根下两条给 \(H\) 保律的独立热流终点的中心化交乘。PS15 不声称有限离散步已是真热流。

在 PS15 中取 \(\beta>0,\ d\ge5,\ \ell=\lfloor(d-1)/2\rfloor\)。对 \(1\le J\le\ell\)，取
\[
 \alpha=J/\ell,\qquad t=\frac{\ell^2}{26\beta J},\qquad
                    \Lambda=\frac{13\beta J^2}{\ell^2}.
\]
则 \(At\le J/2,\ k_*\ge\ell,\ 2t\Lambda=J\)。由
\(\sinh J=e^J(1-e^{-2J})/2\) 得
\[
 \epsilon_*\le e^{-J}+2J e^{-3J/2}\le 3e^{-J}.
 \tag{PS16}
\]
例如第一步只需 \(e^2<23/3\)，第二步用 \(J e^{-J/2}\le2/e\)。以一个整片批为例，所有能量和源均按 PS3 的条件空间取。用 \(|F_i|\le6\beta\)、\(|v_i|,|d_i|\le1+|Z_i|\) 得
\[
 \sum_D\mathbb E\|r\|_H^2
      \le \sum_D\mathbb E|R|^2\le C(1+\beta)^2\,|M| .
 \tag{PS17}
\]
可取 \(C=10^5\)，因为 \(\mathbb E|Z_i|^6=4\cdot6\cdot8\)。在一次高斯采样中 \(Y\) 与 \(Z\) 并非独立，不需把它们分开。PS16–17 可在给定盒宽、格距及源数后选择，适用于一批、逐边或任何预定分批。

## 6　真热浴的版本，截窗系数不含裸耦合

### 6.1　同一条件后验

现在固定 \(H\)，把 \(\mathsf E_i\) 记作给其余原边、按 PS3 条件重抽边 \(i\) 的平均，取
\[
 L_i=1-\mathsf E_i,\qquad L=\sum_{i\notin A} L_i,\qquad
 A_i(f)=\|L_i f\|_H^2 .
 \tag{PS18}
\]
这一节每个自由边的时钟速率为一。给定条件后，\(\mathsf E_i\) 是正交投影。PS5–7 的证明不变，条件均值零用塔性质。固定格给定有限的高斯观测时，对自由变量的密度上下有正界，按乘积方差分解有谱隙。只用有限热流时只须零空间为常数，后者也可直接从严格正密度得到。对 \(i\ne j\)，有
\[
 Q_{ij}(f)=\langle L_i f,L_j f\rangle_H\ \ge\
 \begin{cases}
 0,&i,j\text{ 不共面},\\
 -\sqrt{A_i(f) A_j(f)},&i,j\text{ 共面}.
 \end{cases}                                                     \tag{PS19}
\]
首行更精确为 \(\|L_iL_jf\|_H^2\)，因给其余原边时两边独立。次行是 Cauchy。二者用的条件集都含 \(H\)，不能将一根边的钉换成去掉高斯场的钉。

因此在 PS10 中可直接用 \(C_k=\|L_{\chi^{(k)}}G_H\|_H^2\)。当所有增量非负，共面项没有层间交叉，非共面项的交叉带负号，故 PS10 的第一个上界仍成立。由 PS19，PS11–16 分别以 \(\beta\) 换成 \(1\)，将每个梯度平方换成 \(A_i\) 即成立。具体地，在 \(B(v)\) 中使用 \(\sum_i\omega_i^2\langle u_v,L_i u_v\rangle_H\)，其导数仍为 PS13。远端梯度的混合项用 \(L_i^2=L_i\)。这给出同一源的显式条件
\[
 \boxed{\displaystyle
 2 I_\rho(M:E\mid W)\le
   \sum_D\mathbb E\,
      \|\mathbf 1_{(0,13J^2/\ell^2]}(L)(R-\mathbb E_H R)\|_H^2
       +3\cdot10^5 e^{-J}(1+\beta)^2 |M|.}                         \tag{PS20}
\]
若 \(J\ge\log(10^6(1+\beta)^2(1+|M|))\) 且 \(J\le\ell\)，余项小于一。源仍含 \(\beta\)。截窗无裸耦合因子的代价是改用按条件重抽的算子。两种慢谱不逐根相等。

### 6.2　每个面只用一对边的精确改进

给定其它所有原边 \(\xi\) 和 \(H\)，记 \(\rho_{ij}(\xi)\) 为这对边的最大相关，即两边去均值的单边函数的内积与各自范数之积的比值上确界。令 \(A_i(f\mid\xi)=\mathbb E_H[|L_i f|^2\mid \xi]\)，则
\[
 Q_{ij}(f)\ge
   -\mathbb E_H\big[\rho_{ij}(\xi)
       \sqrt{A_i(f\mid\xi) A_j(f\mid\xi)}\big].                   \tag{PS21}
\]
证明时在两边条件空间先去掉常数。令 \(P,Q\) 分别是只读第一、第二根边的投影，\(a=(I-P)f,\ b=(I-Q)f\)。在两单边子空间闭和的正交补上两份残差都等于 \(f\) 的同一分量，内积非负。在闭和内部，按单边条件期望的奇异值 \(\sigma\) 分解。每个二维平面上两条直线夹角余弦为 \(\sigma\)，两条垂线夹角余弦的绝对值也为 \(\sigma\)。单边未配对方向内积为零。取绝对值上界再用 Cauchy 即得。该两边核有正有界密度，去常数后的条件期望为紧算子，\(\rho_{ij}<1\)。这一论证适用于实向量输出。积分前可用 Young 权重拆开两项。体区中一对互为上下边的条件律，正是共用一张面、余各五钉的真实双边律。若平均 \(\rho_{ij}\) 时先扔掉梯度或残差权，这个改进一般不成立。

### 6.3　扩到任意逐边的前缀

以下给另一张只用有界读数的表。把 \(M\) 的原边分别用立方格分割 \(S^3\)，每个实坐标在 \([-1,1]\) 等分成 \(2^l\) 段，取
\[
  l=\left\lceil\log_2(48(1+\beta)(1+|M|))\right\rceil,
  \qquad n_*=4l|M|.
\]
若 \(M\) 空则所有信息为零。给 \(W\)，按任意预定次序读这些位。给以前的记录 \(\eta\) 和 \(W\)，当当前位 \(B\) 满足 \(p=\Pr(B=1\mid W,\eta)\in(0,1)\) 时取
\[
 f=(B-p)/\sqrt{p(1-p)} .
\]
取值已定时记 \(f=0\)。热浴 PS18 施于给 \(W,\eta\) 的**整只原圆**，每边只在该边已报的格内重抽。每根边允许的集合只由自己的位决定，给定记录后仍是积支撑。任何空格不需计算。即使局部允许集不连通，该热浴的零空间也只有常数。给当前及以后各位一律不提前切格。

对当前一位用 \(D_{\rm KL}\le\chi^2\) 得
\[
 I(B:E\mid W,\eta)\le
          \mathbb E_{W,\eta}\|\mathbb E[f\mid W,\eta,E]\|^2 .
\]
内层范数对给 \(W,\eta\) 的条件律计算。给定 \(M\) 整张位表后，任意两份相容的中片在每边距离至多 \(4\cdot2^{-l}\)。固定外部时替换中片，原作用差至多 \(24\beta|M|2^{-l}\)，就算一张面有多次替换也由逐边三角不等式成立。归一、投影到 \(E\)、按记录混合后，给两份相容中片的条件概率比至多 \(\exp(48\beta|M|2^{-l})\)。因此未报的条件信息至多一。对每一位应用 PS15–16，源只依赖一根中片边，\(\ell=\lfloor(d-1)/2\rfloor\) 可仍用原值，得
\[
 \boxed{\displaystyle
 I_\rho(M:E\mid W)
   \le1+\sum_{\mathrm{位}}\mathbb E_{W,\eta}
        \|\mathbf1_{(0,13J^2/\ell^2]}(L) f\|^2+3n_*e^{-J}.}        \tag{PS22}
\]
此处 \(1\le J\le\ell\)。例如取 \(J=\log(3(1+n_*))\) 则头尾合计至多二。保留精确的条件方差归一，极小的 \(p\) 不使余项变大。式中每一位均可将投影平方换成 \(\|\exp[-\ell^2 L/(26J)] f\|^2\)，并删去一份 \(n_* e^{-J}\)。PS22 的有限表可用后验前缀原场上的两支独立热浴测试。它需要真实的条件根，未给出这些根的低成本生成。

### 6.4　扩散算子的精确校对

回到 §2 的微分算子，令 \(\lambda=u/(1-u)\)。PS4 还给出向量恒等式
\[
 R-\mathbb E_H R=((1+\lambda)I-L)(X-\mathbb E_H X).
 \tag{PS23}
\]
这里 \(L\) 作用于每个坐标，\(Lx_i=L_i x_i\)。给 \(E\) 后 \(Lx_i\) 的条件均值仍为零。对固定 \(\lambda\) 的谱窗，PS23 可直接用为读数变换。在全精度积分中要保留 \(1+\lambda\) 或换回 PS1。把 PS23 直接照抄给 PS18 的投影算子不成立。

## 7　两种普通短圆实验

### 7.1　缩小格室

只在 [GG22](../physical-grid130/README.md) 的同历史、同截面和峰心错位假设下取它的第二行，单只格室，额外记录为空。该文用 \(L=\log X\)，\(\delta\) 为同一热峰上的错位率。将该文的格室半宽另记 \(b=K_0 L^{-1/3}\)，避免与全迹平台数 \(h\) 混淆。先给足够大的固定 \(K_0\)，原格按该层先后限处理。给定实际 \(d\) 个时间格步，记 \(\mathcal B(b)\) 为双倍条件信息的任一上端，例如 PS5 汇总、PS12、PS20，或 PS22 右边乘二。于是
\[
                b^3\mathcal B(b)\ge(\delta-o(1))K_0^3.            \tag{PS24}
\]
故若沿同一列取层上极限后，再沿无界的 \(K_0\) 使左侧为 \(o(K_0^3)\)，可排该列的持续正错位。特别是用同一常数的 \(O(b^{-3})\) 已足。用 PS22 取 \(J=\log(3(1+n_*))\)，若错位持续，位读数在各自真实前缀条件下投到 PS22 的窗口的平方总和至少为 \((\delta/2-o(1))L\)。这里 \(\log h=L+o(1)\)。\(J/\ell\to0\) 是**先在每层固定物理格室细化**的结论。不会从单一固定粗格外推。也没有把 \(2Q\) 或某个高权态当作有原作用的概率。

### 7.2　固定格室

另在 [SB17](../physical-slit131/BRIDGE.md) 的条件下，普通未筛圆上一只格室可固定两面空间短墙的位置、时宽和补弧余量。中片离两时间端片各有正距，另两空间轴完全绕满。记长冷圆单片和普通单片为 \(q,\pi\)，\(\gamma_B=\int\min(q,B\pi)\)。则
\[
        \mathcal B(b)\ \ge\ 2(\gamma_B/B-o_B(1))\log h,
                       \qquad 0<B<\infty\ \text{固定}.           \tag{PS25}
\]
这里 \(b\) 只标记该实验。特别，若在一只固定格室上证得 \(\mathcal B=o(\log h)\)，则 \(q,\pi\) 渐近互相奇异。结合 [FT46–51](../physical-filter131/README.md)，每个极限正权组上，\(hp_j=O(1)\) 的冷类只能承载消失的总质量。反过来，即使错位为零，只要 \(\gamma_1\) 有共同正下端，PS20 和 PS22 在固定宽度就都需要对数级的条件慢谱投影。PS25 保留剩下的逃逸方式，包括冷类总质量消失，及它们全部集中在 \(hp_j\to\infty\) 的部分。

两项可分别取不同的试探，但不能把 PS24 和 PS25 的下端相加。PS12 的异边项可直接按 WD32–33 在原面计算。给 \(H\) 的单边势会改变对角项，PS6 保留其完整平方。在 [WD52–55](../physical-ward130/README.md) 下使用相同的原场坏面概率时，对非负的条件量须先联同其梯度权在 \(H\) 上平均，且条件梯度的高次矩需要重新给出。特别地，固定条件下小的坏面概率和未给条件的矩界不能互相替代。

本页没有得到 PS24 或 PS25 的动力学上端。PS2–23 只用有限原格。三色自由场也有局部传播估计，单靠传播长度不排除它。针对原物理表的条件与三类对照见[本组总稿](README.md)。
