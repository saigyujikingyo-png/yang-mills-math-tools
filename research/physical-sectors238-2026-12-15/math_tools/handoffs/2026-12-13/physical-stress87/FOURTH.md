# 原剪切的归一四阶矩在无隙时必须多大

本节针对同一十月提取的混合表或任一支撑相，\(m=m_D\)。取与前文空间旋转等价的 \(D=J_{22}-J_{33}\)，Minkowski 场为 \(T_{33}-T_{22}\)，仍记作 \(D\)。置
\[
 f_R(y)=R^{-4}\prod_{\mu=0}^3 f(y_\mu/R),\qquad
 A_R=D(f_R),\qquad
 a_R=\langle A_R^2\rangle,\qquad b_R=\langle A_R^4\rangle,\qquad
 U_R=b_R/a_R^2 .
\]
\(f\) 是固定实、偶、非负、光滑、积分一的测试，支撑在 \((-1/200,1/200)\)。这两阶矩都在 Minkowski 原场公共域上作**同一实涂抹**。混合时先分别取两矩的平均再作比，\(D\) 在每相本就没有真空项。\(C(t)\) 仍为原分离欧氏剪切。

## 1　结论及可检验的条件

只对二倍比值要求一个任意有限上界 \(K\)，即
\[
     \frac{C(t)^2 C(4t)}{C(2t)^3}\le K\quad(t\ge T).             \tag{89}
\]
这里 \(K\) 可以大于 64。此条件可由原能量方差 \(t^2(\log C)''\) 在长距有界给出，也可单独检验。则有严格常数 \(k_0>0\)，使所有充分大的 \(R\) 满足
\[
 \boxed{\displaystyle
      R^8 C(4R)\,U_R\ \ge\ k_0 e^{-12mR}.}                       \tag{90}
\]
若在一批相上有共用的 \(K,T\)，则 \(k_0\) 及起始时间也可共用。即便不假定 (89)，也有
\[
 \boxed{\displaystyle
       \log U_R=o(R),\qquad
      -\lim_{R\to\infty}\frac1R\log[\,R^8 C(4R)U_R\,]=4m .}     \tag{91}
\]
所以在 (89) 下，\(m>0\) 等价于 \(R^8 C(4R)U_R\) 的下极限为零，且混合读数给出
\[
     \Delta_\xi\ge \frac1{24R}
            \left[\log \frac{k_0}{R^8 C(4R)U_R}\right]_+
\]
对同一提取每一相成立。此式以 (90) 的有效常数和起始时间为前提，未给出可直接代入的普适数值。

不预设 (89) 时，若无隙且 [MASS](MASS.md) 的 \(\limsup \mathcal V\) 有限，则 (89) 自动成立。由 [LONGITUDINAL (52)](LONGITUDINAL.md)，有 \(q=-tW'/W\le p<\infty\) 于充分远处，取 \(p\ge6\)。于是 \(W(2t)\ge2^{-p}W(t)\)，再用正的 [SPECTRUM (30)](SPECTRUM.md) 得 \(C(2t)\ge2^{-p}C(t)\)，足以给 (89)。所以**有限**的质量方差上极限加上 \(R^8 C(4R)U_R\) 下极限为零也足以证明正隙。没有要求该方差压到临界常数 \(4.48247\ldots\)。

另一种推论是，若无隙且 (89) 成立，则存在固定 \(N\) 使
\[
 \boxed{\displaystyle
              \inf_{R\gg1} R^6 S_N(1/R)U_R>0,}                 \tag{92}
\]
其中 \(S_N\) 见 [ALLWORDS](ALLWORDS.md)。如果 \(\int_{(0,1]}s^{-3}d\sigma<\infty\)，则 \(U_R\to\infty\)。若 \(\int_{(0,1]}s^{-2-\alpha}d\sigma<\infty,\ \alpha>1\)，则 \(U_R/R^{2\alpha-2}\to\infty\)。可取更大的 \(N\)，在 \((0,1]\) 对 \(R^{4+2\alpha}S_N(1/R)\) 用逆矩支配收敛，高端由 (U3) 控制。这给慢变无隙例的多点代价。例如 [SEPARATION (69)](SEPARATION.md) 的第 II 组若还要满足真实局域荷和原四点正性，就必须有 \(U_R/R^6\to\infty\)。第 III 组没有这个特定的逆矩前提。

## 2　空间横向剪切保留正号

依 [CHARGE §3](CHARGE.md)，取 \(a=1/40,\ \tau=aR,\ \ell=(2+10a)R\)，远词 \(B_R\) 取 \(A_R\) 沿 \((\tau,\ell,0,0)\) 的平移。两测试的支撑满足该节的近端与远端几何，直接使用局域时间荷 \(Q_R\)。两词都对称，且彼此类空分离，故
\[
 \|B_R A_R\Omega\|^2=\langle B_R^2\Omega,A_R^2\Omega\rangle\le b_R .
\]
由 Ward、(62) 和远词与荷的交换性，
\[
       |\partial_\tau\langle B_R\Omega,A_R\Omega\rangle|
                  \lesssim_N R^2\sqrt{S_N(1/R)b_R}.              \tag{93}
\]
这是原涂抹下确切的四点代价，没有取 \(k\to\infty\)。

沿用 [CHARGE (63)](CHARGE.md) 的 \(d\beta=c\delta_0+\frac43d\nu_2+\frac19 d\nu_0\)，其中 \(d\nu_2=s^{-2}d\sigma,\ d\nu_0=s^{-2}d\rho\)。记
\(B_N(R)=\int (1+R\sqrt s)^{-N}d\beta\)。对该横向剪切，省略共同壳测度后，极化正密度为
\[
  (p_2^2-p_3^2)^2 d\beta(s)
   +[\,4s^2+4s(p_2^2+p_3^2)\,]d\nu_2(s).                        \tag{94}
\]
这是 [READER §2](../physical-shear86/READER.md) 的动量式，不作角平均。因为没有 \(p_1\)，[CHARGE (66)](CHARGE.md) 的移线原样成立，将那里的 \((s+u^2)^2d\beta\) 换成 (94)。两测试同形，虚轴因子为 \(\widehat f(iRu)^2\widehat f(iRE')^2\)，横向因子为 \(\prod_{j=2,3}|\widehat f(Rp_j)|^2\)。求导后 \(u\sinh(u\tau)\) 非负。只取 \(1<Ru<2,\ c_1<Rp_2<2c_1,\ |Rp_3|<c_1/4\)，其中 \(c_1>0\) 固定足够小。此时 (94) 第一项至少为常数乘 \(R^{-4}d\beta\)，体积乘 \(u/E'\) 至少给常数乘 \(R^{-3}/(1+R\sqrt s)\)。和 (65) 同理，
\[
        \partial_\tau\langle B_R\Omega,A_R\Omega\rangle
                      \gtrsim R^{-7}H(4R) .
\]
因为 \(4>2+10a\)，剩余的固定多项式代价由指数差吸收。在实动量侧，(94) 的系数至多常数乘 \(E^4\)。用测试在实轴的快速衰减和 \(\mathbf p\mapsto R\mathbf p\)，得到 \(a_R\lesssim_N R^{-6} B_N(R)\)。结合 (93)，
\[
   H(4R)^2 \lesssim_N R^{18} S_N(1/R)b_R
           \lesssim_N R^6 S_N(1/R) B_N(R)^2 U_R .                \tag{95}
\]
第一步对各相积分时用 Cauchy–Schwarz，第二步用混合 \(a_R\) 本身的界。所以两步对混合表仍成立。

## 3　把倍比条件用在质量尾部

设 \(d(t)=\log[C(t)/C(2t)]\)。有 \(2d(t)-d(2t)\in[0,\log K]\)，下界来自对数凸性。因 \(d(t)/t\to m\)，将这个差按 \(2^{-j-1}\) 沿二倍列求和得
\[
       0\le d(t)-mt\le\log K \qquad(t\ge T).
\]
令 \(p=\max\{6,\log_2 K\}\)。取固定 \(N>p+10\)。则有
\[
             B_{N-4}(R)\lesssim e^{4mR}H(4R).                   \tag{96}
\]
事实上，[LIFT (5)](LIFT.md) 中只取 \(2<tE<3\) 即得 \(\beta([0,t^{-2}])\lesssim H(t)\)。对 \(R\sqrt s\le1\) 用 \(H(R)\) 控制，在 \(2^j<R\sqrt s\le2^{j+1}\) 上用 \(2^{-(N-4)j} H(R/2^{j+1})\)。当 \(R/2^{j+1}\ge T\) 时，每段的 \(H\) 至多为 \(2^{(p-6)(j+3)}e^{4mR}H(4R)\)，所得级数可和。余下质量有固定正下界，给 \(O(R^{4-N})\)，可由 \(e^{4mR}H(4R)\gtrsim R^{6-p}\) 吸收。后一式只需从 \(4R\) 二分至 \([T,2T]\)，在该固定区间用 \(C(2T)>0\)。若要求逐相一致的正下界，可用 (U3) 的共同固定质量窗。

由定义 \(S_N(1/R)\lesssim R^{-4}B_{N-4}(R)\)。在 (95) 中先对两个 \(B_N\) 用 (96)，得 \(R^6 S_N(1/R)U_R\gtrsim e^{-8mR}\)。这给 (92)。再对 \(S_N\) 用同一估计即为 (90)。

## 4　有隙端的四点代价确实次指数

由 Wightman 温和性，固定形状的 \(f_R^{\otimes4}\) 给 \(b_R\) 至多按 \(R\) 的固定幂增长。混合表也有同一性质，见 [Completed.at_boundary](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L61-L74)。下面说明 \(a_R\ge e^{-o(R)}\)，即使 \(m>0\) 也成立。

实轴有 \(|\widehat f|\le1\)，且
\[
              \int_{\mathbb R}
                   \frac{-\log|\widehat f(u)|}{1+u^2}\,du<\infty .      \tag{97}
\]
为直接证明，取 Fourier 号 \(e^{iuy}\)，把测试平移到正半轴。其变换 \(F(z)\) 在上半平面有界于 1，且 \(F(i)>0\)。将 \(z=i(1+w)/(1-w)\) 代入，在 \(|w|=r<1\) 上用 \(\log|F|\) 的次调和均值不等式。对 \(-\log|F|\ge0\) 用 Fatou 取 \(r\uparrow1\)，得到 (97)，因为圆周归一测度推为 \(du/[\pi(1+u^2)]\)，平移不改变实轴模。

取共同的固定质量窗 \(0<s_0\le s\le s_1<\infty\) 使 \(\sigma\) 在其中有正量。取 \(1\le p_i\le2\) 的实动量立方体。在 (94) 只用 \(4d\sigma\) 项，壳分母也有固定正下界可用。对每个 \(p_i\)，
\[
      \int_1^2-\log|\widehat f(Rp_i)|\,dp_i=o(R)
\]
由 (97) 的尾积分得到。对 \(E=\sqrt{s+|\mathbf p|^2}\)，固定 \(p_2,p_3\) 将 \(p_1\) 换成 \(E\)，Jacobian 一致有界，\(E\) 位于正紧区间内，故同样成立。对立方体平均用 Jensen，得
\[
     \int_{[1,2]^3}|\widehat f(RE)|^2
                    \prod_i|\widehat f(Rp_i)|^2d^3p\ge e^{-o(R)}
\]
一致于所取质量窗。于是 \(a_R>0\) 且有上述下界。再由 \(b_R\ge a_R^2\)，得到 \(0\le\log U_R=o(R)\)，即 (91)。

(90)–(92) 不要求场词阶数增加。它们仍需要对原理论给出真正的四点控制。仅用四阶矩非负，或只用 \(U_R\ge1\)，都不能完成缺少的上界。

