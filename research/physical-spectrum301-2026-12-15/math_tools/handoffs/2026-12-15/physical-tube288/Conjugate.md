# 保留单步收缩并用热共轭表示同片双线

这是一条独立的加强证明。沿用 [原稿](README.md) 的原圆、原角点、删边记录和 H1，\(\beta,b\to\infty,\ 1\le a\le b\le A\beta,\ N_{\min}\ge4b\)。令 \(s^2=b/\beta,\ n\asymp b^{1/12}\) 为原稿的奇数截断。依赖 [Rows](Rows.md) 的 R1–8、R9 的 \(h=b\) 情形和 [Transport](Transport.md) 的 T5、T10。只需 [Local](Local.md) 的 L1–2 输入。下文给出
\[
\begin{split}
 E\,s^{3+m}\|\nabla^m(p-k_t)\|_\infty &\le C_{A,m}\, b^{-1/48},\\
 E\|p-k_t\|_1 &\le C_A b^{-1/48},\\
 E\{D(p\Vert k_t)+D(k_t\Vert p)\} &\le C_A b^{-1/24}.
\end{split} \tag{S1}
\]
窄矩形 \(a\le n\) 的前两式还可取 \(b^{-1/24}\)。所有结论对原记录的任一子 \(\sigma\) 代数保持。期望都包括原场中实际出现的记录分布。原稿 H2–3 也有其独立证明。

## 1　同一个群值随机中心

记 \(\mathcal O\) 为真实管外，\(k=k_t\)，Haar 为 \(dh\)。由离散最大值原理，\(G\) 在原点之外的最大值取于六个近邻，因 \(G(z)\to0\)，且 \(G\) 在其余点调和。用 \(6(g-G_1)=1\) 得
\[
                   s^2/3\le t\le4gs^2.                              \tag{S2}
\]
以下先给定 \(\mathcal O\)。宽矩形取 \(M\) 为 R7 的有序积。窄矩形取 \(x,y\) 与 R5 同，另抽独立的
\[
 Y_1,\ldots,Y_b\sim k_{G_D(x,y)/\beta}.
\]
这些变量仅用于描述近似律。自 \(M^{(0)}=1\) 起，依次对 \(h=1,\ldots,b\) 取 \(l=b-h+1\)，令
\[
 M^{(h)}=Y_l\,m_{x,l}\,M^{(h-1)}\,m_{y,l}^{-1}\,Y_l^{-1}.
\]
将 \(M^{(b)}\) 用与 \(H\) 相同的外部框架共轭回原角点，必要时同取逆，所得记为 \(M\)。以 \(E_*\) 表示只对这些辅助变量取均值，宽矩形即恒等操作。在树规中，对所有 \(j\) 同时有
\[
 K_j V=E_*[\pi_j(Y_l)V\pi_j(Y_l)^*],\qquad
 W_{j,h}=E_*\pi_j(M^{(h)}).                                        \tag{S3}
\]
第一式来自共轭表示的无穷小生成元 \(D_i=[d\pi_j(e_i),\,\cdot\,]\)，热时间 \(u\) 对应 \(\exp[(u/2)\sum D_i^2]\)。第二式由独立性按显示的次序迭代，无需交换任何因子。由基本表示及 \(\theta(M)\le(\pi/2)|1-M|\) 得
\[
 \gamma=E_*\frac{\theta(M)^2}{s^2},\qquad
 E\gamma\le
 \begin{cases} C_A/\sqrt n,&a>n \quad\text{由 R8},\\
                C_A/n,&a\le n\quad\text{由 R9 在 }h=b .
 \end{cases}                                                       \tag{S4}
\]
窄矩形用的是 \(E E_*|1-M|^2=2E[1-\Re\langle I,W_{1,b}\rangle]\)。此法保留由共同波动产生的随机共轭，省去撤除及恢复 \(K_j\) 的步骤。

定义条件近似密度
\[
                q(h)=E_* k(M^{-1}h).
\]
它对外部可测。其 Fourier 系数按 \(\widehat p_j=\int\pi_j(h)p(h)\,dh\) 约定，等于 \(e^{-\lambda_j t/2} E_*\pi_j(M)\)，\(\lambda_j=j(j+2)\)。

## 2　逐片保留收缩

令 \(\rho_j=(1+\lambda_j/(6\beta))^{-1/2}\)。每个活动步的精确条件算子 \(A_l\) 和 R4、R5 中的主项 \(B_l\) 都满足
\[
                       \|A_l\|,\ \|B_l\|\le \rho_j .                \tag{S5}
\]
单点用矩阵算子范，双点用归一 Hilbert–Schmidt 空间的算子范。对 \(A_l\)，再条件于该片除所读 \(x\) 键外的所有键。该键有六钉密度，用 [Density](Density.md) 的得分分部即有上端 \(\rho_j\)。在双点中，即使 \(a=1\)，此时 \(y\) 键也固定，右乘为等距，混合后仍有同一上端。对 \(B_l\)，简单游走的第零步给 \(G_D(x,x)\ge1/6\)。因 \(0<\Lambda\le12I\)，
\[
 \Gamma_D=\langle\delta_x-\delta_y,\Lambda^{-1}(\delta_x-\delta_y)\rangle
      \ge 2/12=1/6 \qquad(x\ne y).
\]
故每个主项至多 \(e^{-\lambda_j/(12\beta)}\le\rho_j\)。

活动步数 \(N\in[b/2,4b]\)。用 \(t_D\) 表 R7 的总时间或窄矩形的 \(b\Gamma_D/\beta\)。于是 \(t_D\ge s^2/12\)，且 \(|t_D-t|\le C_A s^2/n\)。沿真实次序作望远镜，每项仍有 \(N-1\) 个收缩，角部及外部框架的酉矩阵保范。对 \(1\le j\le\sqrt\beta\)，R4–6 和 S3 给
\[
 E\|\widehat p_j-e^{-\lambda_j t_D/2}E_*\pi_j(M)\|_{\rm HS,norm}
    \le C_A (js)^3 n^{-1}\rho_j^{N-1}
    \le C_A (js)^3 n^{-1}e^{-(js)^2/72}.                           \tag{S6}
\]
末步用 \(N-1\ge b/4\)，\(\lambda_j\le3\beta\) 及 \(\log(1+u)\ge2u/3\) 于 \(0\le u\le1/2\)。把 \(t_D\) 换成 \(t\) 的费用至多 \(C_A n^{-1}(js)^2e^{-(js)^2/24}\)。

对 \(j>\sqrt\beta\)，精确乘积至多 \((1+\lambda_j/(6\beta))^{-b/4}\)。分出一半幂即得 \((7/6)^{-b/8}\)，另一半按 D1 的二项式展开得任意固定阶 \((1+js)^{-\ell}\)。近似律系数由 S2 也有这两种衰减。故对任意固定 \(\ell\) 和充分大的 \(b\)，全体 \(j\ge1\) 满足
\[
 E\|\widehat p_j-\widehat q_j\|_{\rm HS,norm}
       \le C_{A,\ell} n^{-1}\min\{1,(js)^2\}(1+js)^{-\ell}.          \tag{S7}
\]
按原稿 D1 后的 Peter–Weyl 反演，用 \(\ell=m+5\)，有
\[
 E\,s^{3+m}\|\nabla^m(p-q)\|_\infty\le C_{A,m}/n.
\]
又 \(\|E_*\pi_j(M)-I\|_{\rm HS,norm}\le j E_*\theta(M)\le js\sqrt\gamma\)。对 \(q-k\) 用 S2 与同一反演，给 \(C_{A,m}E\sqrt\gamma\)。这证明 S1 首行，并有
\[
 \alpha=s^3\|p-q\|_\infty,\quad v(h)=1+|1-h|^2/s^2,\quad
 J=\int v(p-k)\,dh,\qquad
 E\alpha\le C_A/n,\quad E|J|\le C_A/n+E\gamma.                      \tag{S8}
\]
事实上 S7 在 \(j=1\) 给 \(E|\int v(p-q)|\le C_A/n\)，且
\(\int v(q-k)=e^{-3t/2} E_*|1-M|^2/s^2\in[0,\gamma]\)。

## 3　双向熵的直接比较

以下估计逐份记录成立。写
\[
 T(u,w)=\frac{(u-w)^2}{u+w}\qquad (u\ge0,\ w>0).
\]
它关于 \(u\) 凸，导数 \(1-4w^2/(u+w)^2\in[-3,1]\)。将 \(\log\) 比写成 \(\xi\)，用 \(|\xi|\coth(|\xi|/2)\le2+|\xi|\)（零处连续）得
\[
       (u-w)\log(u/w)\le (2+|\log(u/w)|)\,T(u,w)\quad (u>0).        \tag{S9}
\]
[Density](Density.md) 的 D3 可直接写作
\[
                         |\log(p/k)|\le C_A(v+|J|).                \tag{S10}
\]
这是因为 \(R_o\le(\pi^2/4)\int(v-1)p\le(\pi^2/4)(12g+|J|)\)，只用 S2 和基本字符即可。

**热核平移。** 由 [Law](../physical-perimeter287/Law.md) 的 LD2 证明，在 \(N'\) 根独立密度 \(\propto\exp[(N'/t)\Re x]\) 的乘积中，将六钉上端改用实际 \(N'/t\)，再按 Density §2 令 \(N'\to\infty\)，得到
\[
             k(x)^2\le e^{\theta(z)^2/t} k(zx)k(z^{-1}x).
\]
固定 \(M\)，令 \(\delta=\theta(M)/s,\ k_M(h)=k(M^{-1}h)\)。由 S2 有
\(k_M^2/k\le e^{3\delta^2}k_{M^2}\)，且
\[
 \int v k_M=\int v k+e^{-3t/2}|1-M|^2/s^2\le1+12g+\delta^2 .
\]
当 \(\delta\le1\)，用 \(T(k_M,k)\le k_M^2/k-2k_M+k\)，并将 \(e^{3\delta^2}-1\) 与平移二阶差分分开。后者积分为
\(e^{-3t/2}(|1-M^2|^2-2|1-M|^2)/s^2\le4\delta^2\)。当 \(\delta>1\)，用 \(T(k_M,k)\le k_M+k\)。故由凸性
\[
 \int v T(q,k)\le C_*\gamma,\qquad
 C_*=\max\{(e^3-1)(5+12g)+4,\ 3+24g\}.                             \tag{S11}
\]

**热核尾的可积常数。** 记 \(Y(h)=|1-h|^2\)。在单位三球上 \((\Delta/2)Y=3\Re h\)，\(|\nabla Y|^2\le4Y\)，故
\((\Delta/2)Y^d\le d(2d+1)Y^{d-1}\)。从单位元起对时间积分并递推，得 \(\int Y^d k_t\le(2d+1)!!\,t^d\)。由 \(Y\ge4\theta^2/\pi^2\) 及 Haar 极坐标，
\[
 \int v^{-2}\,\frac{dh}{s^3}\le\frac{\pi^3}{16},\qquad
 \int v\sqrt{s^3 k}\,\frac{dh}{s^3}
 \le B_*:=\left[\frac{\pi^3}{16}
        \sum_{d=0}^4 {4\choose d}(2d+1)!!(4g)^d\right]^{1/2}.      \tag{S12}
\]
第二式用 Cauchy 配对 \(v^{-1}\) 与 \(v^2\sqrt{s^3 k}\)。

**混合误差。** 在 \(q\le2k\) 时 \(\min(q,u)\le2\min(k,u)\)，在 \(q>2k\) 时 \(q\le6T(q,k)\)。于是
\[
 \begin{split}
 \int v|p-q|
 &=\int v(p-q)+2\int v(q-p)_+\\
 &\le |J|+2\int v\min(q,\alpha/s^3)\\
 &\le |J|+4B_*\sqrt\alpha+12 C_*\gamma .
 \end{split}
\]
其中第一项用 \(\int v(q-k)\ge0\)，最后一步用 \(\min(k,\alpha/s^3)\le\sqrt{k\alpha/s^3}\) 和 S12。再用 \(T\) 的导数上界得
\[
              \int v T(p,k)\le37 C_*\gamma+3|J|+12B_*\sqrt\alpha.   \tag{S13}
\]
由 S9–10 及 \(\int T(p,k)\le2\)，平均双向熵至多
\[
            C_A(E\gamma+E|J|+\sqrt{E\alpha})\le C_A/\sqrt n.
\]
且 \(\|p-k\|_1^2\le2\int T(p,k)\) 由 Cauchy 成立。这给出 S1 余下两行。窄矩形中已证 \(s^3 E\|p-k\|_\infty=O_A(n^{-1/2})\)，但 S13 对 \(\|p-k\|_1\) 只直接给 \(O_A(n^{-1/4})\)。为得窄矩形的一范加强，再用
\[
 \|p-k\|_1\le \int v|p-q|+\big(2\int T(q,k)\big)^{1/2}
    \le |J|+4B_*\sqrt\alpha+12 C_*\gamma+\sqrt{2C_*\gamma}.
\]
这里 \(E\gamma=O_A(1/n)\)，即得所称 \(O_A(n^{-1/2})\)。再混合外部用 Jensen，互信息由 \(E D(p\Vert k)=I(H;\mathcal O)+D(Ep\Vert k)\) 也至多 \(C_A b^{-1/24}\)。

上述比较没有要求给特殊外力后仍以单位元为中心，也没有调用条件四阶矩。
