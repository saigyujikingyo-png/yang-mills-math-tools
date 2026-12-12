# 全程原核的次阶下端

沿用 [PIN](PIN.md) 的三个周期、轴路径、时长、频率地板 \(\delta=h^\nu\)，\(\nu=7/10,\ b=1/5\)。\(O_*\) 只允许乘 \(L,1+|\log h|\) 的固定多项式。先考虑任一子段，允许两端分别距所取首尾场的乘积弦距至多 \(h\)。则
\[
 \boxed{\displaystyle
       -h\log\big(B_h^n(X,Y)/\Lambda^n\big)
                \le S_{\rm seg}+O_*(h^{7/10}).}                     \tag{K1}
\]
其中步数 \(n\ge1\)，末端不足一步时按 (P2) 停驻。更重要的是，(K1) 也适用于以下完整路径的端点。

* 在 (P1) 完整定时的首尾各加 \(q=\lceil h^{-1/2}\rceil\) 步停驻，故 \(n=2q+\lceil T_i/h\rceil\)，\(S_{\rm seg}=S_i\)。
* 左端 \(X=\exp(p)\Gamma_0\)，\(p=c+v\)，\(c\in\ker C_{s_0}\)，\(|c|\lesssim h^{2/3},\ |v|\lesssim h\)。右端对 \(Y,\Gamma_n\) 有同样条件。这里 \(c\) 可以是不可积为平坦曲线的核方向。两端无需选同一个 \(c\)。

所有表的 \(N=9V\) 个实变量均照常积分。局部坐标更换与 Jensen 都对完整的时间链作一次。

## 1　中段的二次修正

若 \(0<s<1\)，则每个 \(k\in\ker C_s\) 都是某条真实平坦曲线的初速度。由 (P4) 的 Fourier 分解，除中性色常模的三个空间分量外，所有核方向都在顶点规变的一阶像中。确实该像在每个复块上是 \(k_j=1-e^{\mathrm i(p_j+\sigma\,2\pi s\,\mathbf1_{j=i}/L_i)}\) 张成的纵向线。中性色的三个常分量沿同一色轴，同时指数化仍严格对易。将这条常边路再随参数作顶点规变，即得到任意总切向的平坦曲线。把 \(\mathcal F_s\) 沿曲线求两次导数，得
\[
       D^2\mathcal F_s(0)[k,k]\in\operatorname{ran} C_s .
\]
只有在 \(d(s)\ge h^b\) 才用这一点。写 \(\Pi_s\) 为核投影，\(H_s=D^2\mathcal F_s(0)\)，置
\[
 B_s(y,y')=-\tfrac12 C_s^\dagger H_s[\Pi_s y,\Pi_s y']\quad
                              (d(s)\ge h^b),                        \tag{K2}
\]
其余处置 \(B_s=0\)。这里 \(B_s\) 是双线性映射，原转移始终写 \(B_h(X,Y)\)。在开启区，
\[
 C_s B_s(y,y)=-\tfrac12 H_s[\Pi_s y,\Pi_s y],\qquad
 \|B_s\|\lesssim h^{-b},\qquad \|\partial_s B_s\|\lesssim h^{-4b}.
                                                                    \tag{K3}
\]
由最小正奇异值及 (P4) 即得第一份范数界。后一份可用
\(C_s^\dagger=O_s\operatorname{diag}(u_a^\dagger)O_s^* C_s^*\)，
其中 \(u_a^\dagger=1/u_a\) 在正模上，其他为零。非零 \(u_a\gtrsim h^{2b}\)，其导数及 \(O_s,\Pi_s,C_s,H_s\) 的导数均至多空间多项式。开关处不使用导数界。

在完整路径的左端停驻段令
\(r_j=h^{-1}(1-j/q)c\) 对 \(0\le j\le q\)，其中 \(r_0\) 再加 \(v/h\)。右端对称地定义，其他时刻 \(r_j=0\)。则内部 \(r_j\in\ker C_{s_j}\)，
\[
 |r_j|\lesssim h^{-1/3},\qquad
               h\sum|\Delta r_j|^2\lesssim h^{5/6}+h.              \tag{K4}
\]
任意子段的情形暂取 \(r_j=0\)，先证准确端点。

由 (P6) 的钉桥取 \(x_j=O_jw_j\)，令
\[
 b_j=B_{s_j}(x_j,x_j),\quad z_j=x_j+r_j+h b_j,\qquad
             X_j=\exp(hz_j)\Gamma_j .                               \tag{K5}
\]
\(w_j\mapsto z_j\) 的绝对 Jacobian 恰为一。因为去掉平移和 \(O_j\) 后，剪切项仅依赖核分量且取值在核的正交补中，沿正交补作平移即可。它是全局双射。截断球内 \(h|x_j|\le h^{3/5}\)，
\(h^2|b_j|\lesssim h^{2-b-4/5}=h\)，故逐层指数图单射。由 [第 71 轮 (1006)](../small-flat71/TRANSFER.md) 的密度估计，所有内部 Haar 体积除以每步电归一，给 (P6) 前的 \((2\pi)^{-nN/2}\)，且另有下界因子
\[
 (c_0 h^3)^{-3V}\exp\left[-C n V h^2-C h^2\sum_{j=1}^{n-1}|z_j|^2\right],
\]
\(c_0\) 为单群指数原点处的概率 Haar 密度。第一因子可丢，后者平均对数乘 \(h\) 仅付 \(O_*(h^{2-\nu})\)。确实 (P8) 给
\(\|b_j\|_p\lesssim h^{-b-\nu}\)，\(\|z_j\|_p\lesssim h^{-\nu/2}\)。

## 2　磁价的平均余项

在 (P6) 截断后的条件律上记 \(\mathbb E\) 为期望，\(p\) 阶矩根仍写 \(\|\cdot\|_p\)。要与每个内部层的参考磁价 \(|C_{s_j}x_j|^2/2\) 比较。真实端点磁半价另计。下文令 \(C=C_{s_j}\)，略去 \(j\)。

在开启区 \(r=0\)。由 (K2)–(K3) 和三阶的 Taylor 余项，
\[
 \mathcal F_s(hz)/h=Cx+
          \tfrac h2(H_s[x,x]-H_s[\Pi_s x,\Pi_s x])+\mathcal R,
       \qquad |\mathcal R|\lesssim h^{2-b}|x|^3 .                    \tag{K6}
\]
高次项的整理用球内 \(h|b_j|\lesssim h^{1-b}|x|^2=o(|x|)\)。上式中 \(Cx\) 与显式二次项的平均配对严格为零。显式二次项的二阶矩根至多
\(O_*(h^{1-\nu/2-b})\)，因每项含一个 \((I-\Pi_s)x\)，用 (P8) 即可。余项的二阶矩根是 \(O_*(h^{2-b-3\nu/2})\)。故
\[
 \mathbb E\,[S(X_j)/h^2-|Cx|^2/2]
      \lesssim h^{2-\nu-2b}+h^{2-b-3\nu/2}
                         =h^{9/10}+h^{3/4}.                         \tag{K7}
\]
这里对余项与 \(Cx\) 的交叉只用 Cauchy 及 \(\|Cx\|_2\lesssim1\)。

关闭区且无确定漂移时，直接用 \(z=x\)。二次项和 \(Cx\) 的配对仍为零，故费用至多
\(O_*(h^{2-2\nu}+h^{2-3\nu/2})=O_*(h^{3/5})\)。整个关闭区时长由 (P3) 控，乘回总费用即 \(O_*(h^{7/10})\)。两段停驻还可能有 \(r\ne0\)。内部点 \(Cr=0\)，故
\(\|\mathcal F_s(hz)/h-Cx\|_2\lesssim h^{1-\nu}\)，不靠奇偶性就给 \(O_*(h^{3/10})\) 的单点费用。乘回 \(2qh\) 得 \(O_*(h^{4/5})\)。真实端点有
\(|\mathcal F_s(c+v)|\lesssim |v|+|c+v|^2\lesssim h\)，各端磁价乘回速率至多 \(O_*(h)\)。将所有区域合并，得到
\[
 \frac1h\left(\frac{S(X_0)+S(X_n)}2+\sum_{j=1}^{n-1}\mathbb E S(X_j)\right)
    \le \frac h2\sum_{j=1}^{n-1}\mathbb E |C_{s_j}x_j|^2+O_*(h^{7/10}).
                                                                    \tag{K8}
\]

## 3　电价的同模相消

先看 \(z\) 的差分。相邻两点都开启时，
\[
 \|\Delta b_j\|_2\lesssim
       h^{-b-\nu/2}+h^{1-4b-\nu},                                     \tag{K9}
\]
分别由 (P8) 的 \(\Delta x\) 和 (K3) 的标架变动给出。开关相邻至多两次，粗用 \(O_*(h^{-b-\nu})\)。每个 \(b_j\) 在反号下不变，故与 \(\Delta x\) 的相邻配对均值为零。对完整路径，\(r\) 的增量只在中心停驻段上，那里 \(b\) 恒为零。由 (P9)、(K4)、(K9) 得
\[
 \begin{split}
 h\sum_j\mathbb E|\Delta z_j|^2
 &\le h\sum_j\mathbb E|\Delta w_j|^2\\
 &\quad+O_*(h^{2-\nu}+h^{5/6}+h^{2-2b-\nu}
                       +h^{4-8b-2\nu}+h^{3-2b-2\nu}).
 \end{split}                                                       \tag{K10}
\]
末项是开关的两步。所有这些幂次大于 \(7/10\)。

逐边写 \(D_j=\exp(h z_j)\)，\(c_j\) 如 (P2)。真实电弦平方除以 \(h^2\) 精确等于
\[
 |c_j|^2+\frac{|D_j-D_{j-1}|^2}{h^2}
       +2\left\langle c_j,\frac{I-D_j^*D_{j-1}}h\right\rangle .
\]
第二项至多 \(|\Delta z_j|^2\)，由酉指数差的积分公式。只在 \(c_j\ne0\) 处需估第三项，此处 \(r_j=r_{j-1}=0\)。按矩阵乘积展开，
\[
 \frac{I-D_j^*D_{j-1}}h
 =\Delta z_j-\tfrac h2(\Delta z_j)^2
       +\tfrac h2[z_j,z_{j-1}]+\mathcal R_j,\qquad
 \mathbb E|\mathcal R_j|\lesssim h^{2-3\nu/2}.                       \tag{K11}
\]
逐项检查如下。

* 一次项 \(\mathbb E\Delta z_j=h\,\mathbb E\Delta b_j\)，在全部移动步求和用 (P2) 分部求和，乘回 \(h\) 后至多 \(O_*(h^{2-b-\nu})\)。这一步对开关也成立。
* 第二项的平均模至多 \(O_*(h)\)，由 \(\|\Delta x_j\|_2\lesssim1\) 和 \(h\|b_j\|_2\lesssim h^{1-b-\nu}\)。
* 交换子中 \(x\) 与 \(b\) 的混合项均为奇次，平均为零。\(x,x\) 的项用 (P9)，\(b,b\) 用二阶矩，故这项均值模至多 \(O_*(h^{2-\nu}+h^{3-2b-2\nu})\)。若对 \(x,x\) 一开始就取模，差分估计只给 \(h^{1-\nu/2}\)，会失去所需的精度。

由 \(nh\lesssim1\) 及 (K10) 得
\[
 \frac1{2h}\sum_{j=1}^n\mathbb E|X_j-X_{j-1}|^2
 \le \frac h2\sum_{j=1}^n(|c_j|^2+\mathbb E|\Delta w_j|^2)+O_*(h^{5/6}).
                                                                    \tag{K12}
\]

## 4　还原积分

在 (K5) 所取的原核积分子域上，以截断后的 (P6) 概率密度乘除。对剩余比的对数用 Jensen 下界。由 (K8)、(K12)，参考电磁二次价全部收回，另多的正参考项 \(\delta^2|w_j|^2/2\) 可以丢弃。截断的对数费用小于任意固定幂，Haar 费用已在第 1 节计算。因此
\[
 -h\log(B_h^n(X,Y)/\Lambda^n)
 \le -h\log Z-nh F_0+\frac h2\sum_j |c_j|^2+O_*(h^{7/10}).
\]
由 (P7) 和 (P2) 即证 (K1)。

对于只取子段且外部两端各允许 \(h\) 弦距误差的情形，沿用内部积分域。新磁端价在速率中至多 \(O_*(h)\)。因 (P8) 的增量界及 \(w_0=w_n=0\)，贴紧端点的内部点满足 \(\|x_1\|_p+\|x_{n-1}\|_p\lesssim1\)，其 \(h b_j\) 也有界。相邻真电弦的一阶矩为 \(O_*(h)\)，故改变两端的平均额外电价在速率中至多 \(O_*(h)\)。只有一步时用两端位移和同一估计即可。

这里二次修正依赖于中段所有核方向的可积性。若改为中心化子非阿贝尔的多色常边路，中心化子内的常边三元组未必可积，不能沿用 (K2) 的消项。

