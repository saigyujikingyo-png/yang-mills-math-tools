# 原矩形和乐的双向密度界

式号 LD。取 [O1](Ordinary.md) 下的四维各向同性基本 \(SU(2)\) Wilson 原格，\(k=N_{\min}\)，各轴可有不同周期。取不绕回的 \(a\times b\) 坐标矩形，\(1\le a\le b\)，各边均短于所在周期。原有序环积记 \(H\)，在任一角点取原框架。记
\[
              \sigma^2=\min(1,b/\beta),\qquad
              \theta(h)=\arccos\Re h\in[0,\pi] .
\]
有普适 \(c,C>0\)，对 O1 充分晚的格，\(H\) 对概率 Haar 的连续密度 \(\rho\) 满足
\[
 \boxed{\qquad
 c\,\sigma^{-3} e^{-C\theta(h)^2/\sigma^2}
      \le \rho(h)\le C\,\sigma^{-3} e^{-c\theta(h)^2/\sigma^2}
                  \qquad(h\in SU(2)).\qquad}                    \tag{LD1}
\]
各处常数可以不同。结论是四维**原格**的和乐概率界，未给大环的字符期望下界。以下可只要求四个未投影比不超过固定常数，此时常数相应改变，周界非平凡段取 \(b\le\beta/40\) 且小于最短周期的固定小分数。

## 1　给外部以后的密度

仅放开长边一侧的 \(b\) 条同轴正键。没有一个正面同时含其中两根，因为一个面上的两根同轴边必位于不同横向坐标。给定其余场后，自由边独立，密度各正比于
\(\exp(s_j\cdot x_j),\ |s_j|\le6\beta\)。
逆读、共轭及固定的左右因子均可吸收，环积化作有序积 \(x_1\cdots x_b\)。记其条件密度 \(p\)。

取从一到 \(z\) 的最短李代数对数 \(A\)，\(z_\pm=\exp(\pm A/b)\)。在同一组原变量上写 \(L_j=x_1\cdots x_{j-1}\)，变换
\[
             x'_j=(L_j^{-1}z_\pm L_j)x_j .
\]
它依据**原前缀**三角保 Haar；前 \(j\) 项新积恰为 \(z_\pm^j L_jx_j\)。末值从 \(h\) 变为 \(z^{\pm1}h\)，两边分别换元。给定原积为 \(h\) 的 Haar 纤维，下述两侧积分由 Cauchy 从几何平均取下界。由于
\((x'_{j,+}+x'_{j,-})/2=x_j\cos(\theta(z)/b)\)，逐根估计得
\[
 \sqrt{p(zh)p(z^{-1}h)}
    \ge e^{-6\beta b(1-\cos(\theta(z)/b))}p(h)
    \ge e^{-3\beta\theta(z)^2/b}p(h).                             \tag{LD2}
\]
三角换元的纤维结论也可直接以 \(x_1,\ldots,x_{b-1},h\) 作坐标证明。所有有限格密度连续，故逐点成立。对不同外部条件混合时再用 Cauchy，\(\rho\) 亦满足 LD2。这里完全未求原格动力学的混合时间。

在 \(p\) 的最大点代 LD2，任一端最多为最大值，另一端至少为最大值乘 \(\exp(-6\theta(z)^2/\sigma^2)\)。对半径 \(\sigma\) 的球积分，球体元为 \((2/\pi)\sin^2\theta\,d\theta\)，于是
\[
   \sup p\le C\sigma^{-3},\qquad
   p(g)\ge c\,\sigma^3 p(h)^2
          \exp(-6\,\operatorname{dist}(g,h)^2/\sigma^2).          \tag{LD3}
\]
\(\operatorname{dist}\) 为单位三球测地距。第二式将 LD2 的一端用第一式上控。两式对 \(\rho\) 同样成立。给定真实外部，第一式可以原样用，第二式的中心 \(h\) 不能仅凭外部几何断言在单位元附近。

## 2　用周界上尾定位密度

由 [P2](Fan.md)、[O3](Ordinary.md)、弦距和角距的比较 \(2\theta/\pi\le|1-h|\le\theta\)，在 \(b\le\beta/40\) 时有
\[
                     \Pr\{\theta(H)>t\sigma\}\le C e^{-ct^2}.     \tag{LD4}
\]
其余长边用 \(\theta\le\pi,\sigma^2\ge1/40\) 调整常数。故球 \(B(1,A_0\sigma)\) 对某一普适 \(A_0\) 至少装下一半原律质量，球体积至多 \(C\sigma^3\)，其中有一点 \(h\) 满足 \(\rho(h)\ge c\sigma^{-3}\)。LD3 及 \(\operatorname{dist}(g,h)^2\le2\theta(g)^2+2A_0^2\sigma^2\) 给 LD1 左侧。

反之，任取 \(h\)，将 LD3 在 \(B(h,\sigma)\) 内积分，得到
\[
 c\sigma^6 \rho(h)^2
      \le \Pr\{H\in B(h,\sigma)\}\le C e^{-c(\theta(h)/\sigma-1)_+^2}.
\]
这证明右侧。此处需先取**混合后的** LD2，再在普通圆下定位。直接把 LD4 当作给外部的尾概率会断言任意外力下积都靠近一，在单边上即错。

## 3　尺度、球帽与两种尾

令 \(D=|1-H|\)，任取 \(q\ge1,0<r\le1\)，由 LD1、LD3 得
\[
 c r^3\le\Pr\{D\le r\sigma\}\le C r^3,\qquad
 c\min(1,\sqrt{qb/\beta})\le\|D\|_{L^q}\le C\min(1,\sqrt{qb/\beta}).
                                                                    \tag{LD5}
\]
上矩界由 LD4 及有界性，下界只取角距在 \([z/2,z]\) 的环带，\(z=\min(1,\sqrt q\,\sigma)\)。其概率至少 \(c(z/\sigma)^3 e^{-Cz^2/\sigma^2}\ge c e^{-Cq}\)。特别是 \(1-E\Re H=E D^2/2\asymp\min(1,b/\beta)\)。这一步在 \(b/\beta\gg1\) 只给离开一的固定幅度，不给 \(E\Re H\) 的衰减速率。

对长边还有独立加强。LD2、卷积收缩与两端切段可给
\[
        \sup_{h}|p(h)-1|\le C e^{-c b/(1+\beta)},\qquad b\ge 1+\beta .
                                                                    \tag{LD6}
\]
在 \(b\ge4(1+\beta)\) 时，以两端各 \(\lceil\beta\rceil\) 根作条件积，按 LD3 各有有界二范，剩余至少 \(b/2\) 根用 O2 证明的零均值收缩。短余段直接用 LD3 和增大常数。取平均亦成立。这是未经物理重整的裸环，不将其指数中的格长改为物理时间。

## 4　可估计与不可估计

* 在 \(b/\beta\to0\) 时，上下二次矩的共同量级为周界除 \(\beta\)，面积估计在方形上多损失一个边长。LD1 对任意固定夹角给出代价阶 \(\beta/b\)。上下界没有锁定该指数的首常数，也没有比较不同矩形之间的共同涨落。
* 任意只依赖其它原边的离散或连续记录下，条件密度的上确界、LD2、LD6 由混合保持。LD1 和 LD4 仍须普通圆，或另付对记录选择的概率损失。若记录读取长边本身，连条件密度也可能是点质量。
* 未用非平凡中心的特性。单键私有边反向可在阿贝尔圈复现。该结论不能充当分离物理群的红外输入。
