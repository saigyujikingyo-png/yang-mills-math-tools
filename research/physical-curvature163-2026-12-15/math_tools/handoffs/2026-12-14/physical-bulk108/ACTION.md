# 原面作用的一次差与指数积分

这里用 [CUBE (1)](CUBE.md) 的全部上游输入。加入第 91 轮[同一裸尺度律](../../2026-12-13/physical-renorm91/SCALING.md)只为解释带导数的表达式。没有把未平均格导数换成极限函数的导数。

## 1　连续读数

空间 \(u^3\)，\(u=u_0 e^x\)，\(x\ge0\)。记首根归零普通热迹为 \(K_t=K(tu/2;u^3)\)。设
\[
 X=\frac{K_1^2}{K_2},\qquad D=\frac{K_1K_3}{K_2^2}-1,\qquad
 \delta=1-\frac{K_{3/2}^2}{K_1K_2},\qquad H_t=\frac{t\log K_1-\log K_t}{t-1}.
\]
这里 \(H_2=\log X,\ H_{3/2}=\log X-\log(1-\delta)\)。同一立方上的 \(XD\) 正好是 [CUBE](CUBE.md) 的 \(Q\)。用到 \(D\) 和 \(\delta\) 时分别记 \(V=D,\delta\)。若无严格初值，则
\[
 \boxed{\quad
      \liminf_{Y\to\infty}\frac1Y
              \int_0^Y\log(1+X(x)V(x))\,dx>0 .\quad}              \tag{11}
\]
先固定 \(\sigma\in[0,\ell),\ \ell=\log2\)，在 \(u_0e^\sigma\) 为起点的格点 \(\sigma+j\ell\) 用 (1)。前缀平均的下极限对每个 \(\sigma\) 严格为正。这个下极限是可测函数，不要求常数对 \(\sigma\) 一致。由非负性、Fatou 和满长区间 \([0,N\ell]\) 得 (11)。末尾不足 \(\ell\) 的部分只增大积分。两项 \(V\) 的互换使用[同谱比较 (A3)–(A6)](../physical-prefixaudit107/README.md)或[较短时长 (67)](../physical-masslower105/TRIANGLE.md)。因此即使存在非常大的短时峰，只要该对数积分沿一列为 \(o(Y)\) 就足够。

如另有[整数定理](../physical-integer104/README.md)所述的有限重平台收敛，即所有固定比例时长的 \(K\) 都趋向同一有限整数，则沿立方冷端 \(Q\to0\)。此处不从某相可见场的正隙反推有限盒的热迹收敛。

## 2　一次差允许有符号相消

取 \(t=2,V=D\)，或 \(t=3/2,V=\delta\)。取任意连续正权 \(w\)，令
\[
 B_{t,w}(Y)=\max_{0\le z\le Y}
      \left[H_t(z)-H_t(0)+\int_0^z w(x)V(x)\,dx\right].           \tag{12}
\]
若 \(w\) 非增且无严格初值，则
\[
 \boxed{\qquad \int_0^\infty w(x)e^{-B_{t,w}(x)}\,dx<\infty .\qquad} \tag{13}
\]
实际上写 \(A(x)=\int_0^x wV\)。因 \(\log X\le H_t\)，有
\[
 \int_0^\infty w e^{-B_{t,w}}\log(1+XV)
      \le\int_0^\infty w e^{-B_{t,w}}XV
      \le e^{H_t(0)}\int_0^\infty A'e^{-A}\le e^{H_t(0)}.
\]
对 \(f=w e^{-B_{t,w}}\) 和 \(G(y)=\int_0^y\log(1+XV)\)，(11) 给 \(G(y)\ge cy-C\)，\(c>0\)。每个 \(Y\) 上
\[
 \int_0^Y f\,dG=f(Y)G(Y)+\int_{(0,Y]}G\,d(-f)
       \ge c\int_0^Y f(x)\,dx-C f(0).
\]
这就得到 (13)。更一般地，用 \(0\le f\le w e^{-B_{t,w}}\) 的任何非增下界也适用，原权本身此时可变动。取 \(w=\theta>0\) 时，无严格初值必有
\[
                 B_{t,\theta}(Y)-\log Y\longrightarrow+\infty .     \tag{14}
\]
因为 \((Y/2)e^{-B_{t,\theta}(Y)}\le\int_{Y/2}^Y e^{-B_{t,\theta}}\)。所以即使沿任意一列 \(Y\to\infty\) 满足 \(B_{t,\theta}(Y)\le\log Y+O(1)\)，也给共同正隙。若有 \(B_{t,\theta}(Y)\le\log Y+\log\log Y+O(1)\) 在全部充分大 \(Y\) 成立，则由积分发散也足够。这里 \(Y\) 为物理长度的对数，\(\theta\) 任意小但固定。没有丢去 \(\theta V\)。

## 3　原格实现

固定 \(Y\)，按[原作用 (8)–(12)](../physical-masslower105/LOCAL.md)取 \(n\) 为四的倍数，格距 \(a\) 满足 \(na\to u_0/2\)，空间格边 \(2n\)，\(V_{\rm lat}=(2n)^3\)。对所有 \(x\in[0,Y]\) 取同一裸史的位移 \(B_{N,p}-c_G x\)。记 \(L\) 为短臂中心一个顶点上四根正向出边的六面总价的平均，\(C_t=c_G nV_{\rm lat}(\mathbb E_{tn} L-\mathbb E_n L)\)。原格逐点有
\[
          H_{t,\rm raw}'=-\frac t{t-1}C_t .
\]
从而 (12) 完全等于
\[
 \lim_{\rm orig}\ \sup_{0\le z\le Y}
     \int_0^z\left[w(x)V_{\rm raw}(x)-\frac t{t-1}C_t(x)\right]dx. \tag{15}
\]
先按同一原限序在每个固定紧段取热迹组合的收敛。原函数在这段上一致收敛，故可通过上确界，此后才放大 \(Y\)。单一正 Casimir、无平凡成分时，\(C_t\) 也等于短圆减较长圆的四力平方差乘 \(c_G\beta nV_{\rm lat}/(4C_\rho)\)。多 Casimir 和分支群保留[原作用 (11)](../physical-masslower105/LOCAL.md)中的双线性型和零分量。力平方和面价的差分方向相反。

**仅测无权平方误差。** 对 \(t=2\)，任取 \(0\le\eta<1\)，令 \(v=w/(1-\eta)\)。以同一短圆的前项 \(R_2,\Psi\) 取
\[
      \mathcal E_v=\|R_2-\Psi/v\|^2,\qquad
      \mathcal A(Y)=\underline{\lim}_{\rm orig}
         \int_0^Y v(\mathcal E_v-\eta D_{\rm raw})_+\,dx .
\]
由 [LOCAL (13)](../physical-masslower105/LOCAL.md) 逐格展开，未取正部前为 \(wD_{\rm raw}-2C_2+\|\Psi\|^2/v\)，故 \(B_{2,w}(Y)\le\mathcal A(Y)\)。在 (13) 中若将 \(B\) 换成这个上端仍发散，就能验收。可先将 \(\Psi\) 投到含 \(R_2\) 的子空间，或取实表上的[时间投影 (18)](../physical-masslower105/PROJECTION.md)。不要求未收敛的原二阶读数有有限的极限。

没有得到原 Wilson 大体积冷端所需的这些上端。在 \(\delta,D\) 为正的尺度不变对照上，\(C_t=0,\ X\) 恒定，\(B_{t,w}=V\int_0^Y w\)，故 (13) 的左边至多 \(1/V\)。仅知道一次作用差很小仍不能排除这一情形。
