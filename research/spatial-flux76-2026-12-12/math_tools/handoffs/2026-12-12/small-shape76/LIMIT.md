# 单轴角积分的连续形状及第一格距修正

沿用 [SHAPE (1222)–(1226)](SHAPE.md)。令 \(n=L_i,\ a=L_j/n,\ b=L_k/n,\ P=(1+a)(1+b)\)，\(d\theta\) 的全周期积分**不归一**。本页两个余项对 \(a,b\) 逼近零或无穷均一致。设
\[
 \begin{split}
  \mathcal T_{a,b}g
     &=\sum_{p,q\in\mathbb Z}\int_{\mathbb R}
            g(t,2\pi p/a,2\pi q/b)\,\frac{dt}{2\pi},\\
  r&=|y|,\qquad D_3(y)=\frac1{24}\left(r^3+
                                     \frac{\sum_\nu y_\nu^4}{r}\right),\\
  F_{a,b}(\theta)&=\mathcal T_{a,b}\big[f_\theta(r)\big],\qquad
  G_{a,b}(\theta)=\mathcal T_{a,b}\big[D_3(y)(-f_\theta'(r))\big].
 \end{split}                                                       \tag{1259}
\]
在 \(r=0\) 令 \(D_3=0\)，\(f_\theta\) 如 (1224)，撇号是对其径向变量求导。写 \(s=|\sin(\theta/2)|\)。

## 1　统一的两阶展开

有
\[
 \begin{split}
 &c P s^2\le F_{a,b}\le C P s,\qquad
      c P s^2\le G_{a,b}\le C P s^2,\\
 &\boxed{\qquad n\Phi_i(\theta)
          =F_{a,b}(\theta)+n^{-2}G_{a,b}(\theta)
                                  +O(Ps^2 n^{-4}).\qquad}
 \end{split}                                                       \tag{1260}
\]
第一行的 \(F\) 界与 (1225) 的证明相同。\(G\) 下端取 \(1\le t\le2,\ |p|\le a/4,\ |q|\le b/4\)。上端和余项用如下对数导数界，\(k=1,2,3\) 时
\[
  |f_\theta^{(k)}(r)|
      \le C_k e^{-c r}\min(r^{-k},s^2r^{-2-k}).
                                                                    \tag{1261}
\]
在 \(r\le1\)，令 \(q(r)=\sinh^2(r/2)\asymp r^2\)。一方面直接微分
\(\log(q+s^2)-\log q\)，另一方面微分
\(\int_0^{s^2}(q+v)^{-1}\,dv\)，得到两种幂。\(r\ge1\) 的指数界由对数直接得到。

将真实的连续时间频率改写为 \(t/n\)，令 \(y=(t,2\pi p/a,2\pi q/b)\) 取在 \(n\) 倍基本频域。给偶周期的端点只取一个频标。该域内
\[
 \begin{split}
 \widehat r&=n\omega\left(\sum_{\nu=1}^3
                           (2-2\cos(y_\nu/n))\right)\asymp r,\\
 \widehat r&=r-n^{-2}D_3(y)+O(n^{-4}r^5).
 \end{split}                                                       \tag{1262}
\]
这是 \(\ell(t)=t^2-t^4/12+O(t^6)\) 和
\(\omega(u)=\sqrt u-u^{3/2}/24+O(u^{5/2})\) 的合成，远离原点用紧域界。因 \(|\widehat r-r|\le C n^{-2}r^3\)，由 (1261) 展开 \(f_\theta(\widehat r)\)，线性项留下 (1259) 的正号，余项至多 \(C s^2 n^{-4}r^2 e^{-c r}\)。频域外 \(r\ge\pi n\)，补入的两项也只需 \(C s^2 n^{-4} e^{-c' r}\) 的界。用横标和时间积分上的指数衰减，总费用至多 \(C P s^2 n^{-4}\)。这同时给出 \(G\) 的上端和 (1260) 的第二行。

令
\[
 I(a,b)=\int_0^{2\pi}\sqrt{2F_{a,b}}\,d\theta,\qquad
 J(a,b)=\int_0^{2\pi}\frac{G_{a,b}}{\sqrt{2F_{a,b}}}\,d\theta .
\]
由 \(G/F\le C\) 及 (1260) 余项的相同相对控制，在非零角展开平方根，积分得到
\[
 \boxed{\qquad W_i=\sqrt{ab}\left[
          I(a,b)+n^{-2}J(a,b)+O(n^{-4}\sqrt P)\right],
       \qquad I(a,b)\asymp J(a,b)\asymp\sqrt P .\qquad}               \tag{1263}
\]
这里 \(\sqrt{ab}=\sqrt{V}/n^{3/2}\)。对所有充分大的 \(n\) 第一格距修正严格为正，阈值不随长宽比变化。

## 2　等价的绕数公式

对每个 \(m>0\)，\(e^{-m|y|}\) 在三维归一 Fourier 积分下的逆变换为
\(m/[\pi^2(m^2+|x|^2)^2]\)，由球坐标积分得到。用 (1224) 的正 Fourier 差形式再对两个横向求和作 Poisson 变换，即
\[
 \boxed{\quad \frac{F_{a,b}(\theta)}{ab}
  =\frac{2}{\pi^2}\sum_{m\ge1}(1-\cos m\theta)
       \sum_{\nu,\mu\in\mathbb Z}
         (m^2+a^2\nu^2+b^2\mu^2)^{-2} .\quad}                       \tag{1264}
\]
逐个 \(m\) 的横向周期化是连续函数，Fourier 系数绝对可和；再按非负和交换两层级数即可。这里的 \(m\) 是轴绕数，和 (1259) 中的原横向动量标号不同。任意非零角，\(F_{a,b}\) 随每个横向比严格增大，而 \(F_{a,b}/(ab)\) 随每个横向比严格减小。前者看 (1259)，后者看 (1264)。

## 3　三种退化层数的角函数

令 \(d=1,2,3\) 表剩余连续频率维数。保留时间这一维，把 \(d-1\) 个横向改为连续积分，余下的横向只取零标号。令 \(F_d,G_d\) 对 (1259) 的相同被积函数取 \(d\) 维归一积分。取 \(\theta\in[0,2\pi]\)，\(w=\theta(2\pi-\theta)\)。则
\[
 \begin{array}{c|c|c}
 d&F_d&G_d\\ \hline
 1&w/(2\pi)& w^2/(48\pi)\\
 2&\displaystyle\frac1\pi\sum_{m\ge1}\frac{1-\cos m\theta}{m^3}
  &\displaystyle\frac7{4\pi}\sum_{m\ge1}\frac{1-\cos m\theta}{m^5}\\
 3&w^2/(24\pi^2)& w^2(2\pi^2+w)/(180\pi^2).
 \end{array}                                                       \tag{1265}
\]
计算时 \(D_3\) 的球均值为 \(r^3(1+3/(d+2))/24\)，因为单位球上 \(\sum\theta_i^4\) 的均值为 \(3/(d+2)\)。对 \(-f_\theta'\) 的径向积分分部，连同
\(f_\theta(r)=2\sum_{m\ge1}(1-\cos m\theta)e^{-mr}/m\)，直接给各阶系数。偶次分母的和可从 \(\sum(1-\cos m\theta)/m^2=w/4\) 连续两次积分并用周期端值依次得到。

以 \(I_d=\int_0^{2\pi}\sqrt{2F_d}\)，\(J_d=\int_0^{2\pi}G_d/\sqrt{2F_d}\)，则
\[
 I_1=\pi^{5/2}/2,\qquad J_1/I_1=\pi^2/64,\qquad
 I_3=2\pi^2/(3\sqrt3),\qquad J_3/I_3=14\pi^2/75 .
                                                                    \tag{1266}
\]
前两式用 \(\int_0^{2\pi}w^{1/2}=\pi^3/2,\ \int_0^{2\pi}w^{3/2}=3\pi^5/8\)。后两式用
\(\int_0^{2\pi}w^2/\int_0^{2\pi}w=4\pi^2/5\)。二维系数由 (1265) 的正级数和一维角积分定义，无需拟合。

量化退化率、短轴的对数形状项和固定短周期的替换均见 [EXTREME](EXTREME.md)。
