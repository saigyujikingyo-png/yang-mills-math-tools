# 四条边同量级时的短段费用

本页补强 [SHORTER (63)](SHORTER.md)。它给出固定比例较短时的统一幂，
并将 [PLANE](PLANE.md) 的反例放在同一个标度上。
取 \(d\le s/2,\ k=K(d),\ z=K(s),\ \theta=d/(s-d)\)。写
\[
       m_0=4^{1+\theta} k(k/z)^\theta,\qquad B=\log(64 m_0^3).
\]
对给定两个末段起点和终点、积分 \(d\) 段的理想热浴成功率有
\[
       \boxed{\qquad
        t_d\ge
        \frac{16^{-6/7}m_0^{-10/7}}
             {16(1+\mathrm e)\lceil 2B\rceil}.
       \qquad}                                                       \tag{66}
\]
在 \(s/d\to\infty,\ k\to\infty\) 时，右端是 \(k^{-10/7-o(1)}\)。
同一盒 \(d,s\) 只用两处完整热迹。真估计可与 (63) 取大。

## 1　正密度与逐项开根

先在一个概率空间上取半正定、逐点非负的核 \(L\)，满足
\[
     0\le L(x,y)\le m_0,\qquad \operatorname{Tr}L\le m_0,\qquad
     \int L(x,y)\,dx\,dy\ge1/2 .
\]
令 \(F(x,y)=\sqrt{L(x,y)}\)，不要求 \(F\) 半正定。设
\(Q=\operatorname{Tr}F^4,\ H=\operatorname{Tr}L^2,\ R=\int L^{3/2}\)，
\(R\) 中用的是逐点幂。
对常数试向量有 \(\int F\le Q^{1/4}\)。积分 Cauchy 与 Schatten Hölder 分别给
\[
      \frac1{4 Q^{1/4}}\le R,\qquad
      \frac{H}{\sqrt{m_0}}\le R,\qquad
      R=\operatorname{Tr}(L F)
        \le Q^{1/4}\|L\|_{4/3}\le Q^{1/4}m_0^{1/2}H^{1/4}.
\]
末步在非负本征值列上插值一、二范数。于是
\[
       Q\ge\max\left(\frac1{16m_0\sqrt H},\frac{H^3}{m_0^4}\right)
         \ \ge\ 16^{-6/7}m_0^{-10/7}.                              \tag{67}
\]
第二步按前项六份、后项一份取几何均值。
正性只用于 \(L\) 的迹预算，逐项开根时没有假设保持算子正性。

## 2　同一原圆的两段

底测度先用原 Haar，令 \(D=e^{-dH_0}, C=e^{-(s-d)H_0}\)，\(H_0\) 是真空扣过的能量。
\(W_r\) 是热时 \(r\) 的对角核，\(\mu(dx)=W_s(x)dx/z\) 为真片边缘。
本页换用 \(\mu\) 作概率空间，与 (63) 使用的测度不同。
在 \(E=\{W_d/W_s\le4k/z\}\) 有 \(\mu(E)\ge3/4\)。两端同时落在 \(E\) 的联合质量至少一半。
在点 \(x\) 处按正谱作 Hölder 给 \(W_{s-d}\le W_d^\theta W_s^{1-\theta}\)。
取
\[
 L(x,y)=\mathbf1_E(x)\mathbf1_E(y)
              \frac{z D(x,y)C(x,y)}{W_s(x)W_s(y)},\qquad
 U(x,y)=\frac{D(x,y)}{\sqrt{W_d(x)W_d(y)}}.
\]
\(L\) 是原两端联合密度在两端同时截断后，对 \(\mu\otimes\mu\) 取的密度。
其半正定性由两核特征张量积给出。
在 \(E\) 上
\[
           L(x,x)\le z(4k/z)^{1+\theta}=m_0,\qquad
           0\le L(x,y)\le m_0 U(x,y)\le m_0 .
\]
因此迹和逐点均付清，适用 (67)。

## 3　同一行比值分组

令 \(F_0=F\mathbf1_{\{U\ge\exp(-B)\}}\)，则
\[
    \|F-F_0\|_4\le\|F-F_0\|_{HS}\le\sqrt{m_0 e^{-B}}
                         =1/(8m_0)\le \|F\|_4/2 .
\]
首、末的四范数是 Schatten 范数。固定两只圆的起点 \(x,u\)，在
\(F_0(x,y)F_0(u,y)>0\) 的点按
\(v(y)=\log U(x,y)-\log U(u,y)\) 将 \([-B,B]\) 等分成 \(\lceil2B\rceil\) 段。
只留 \(y,v'\) 在同一组的四元组。交换这两个终点保持留下的集合。
因交叉比的对数是 \(v(v')-v(y)\)，原热浴换号概率至少 \(1/(1+\mathrm e)\)。
将原布局密度与交换布局密度在该集合上取平均，用几何平均给下端，
再对每组积分得
\[
 \begin{split}
 t_d&\ge\frac{1}{1+\mathrm e}\int d\mu(x)d\mu(u)
       \sum_{\rm 组}\left(\int_{\rm 组}F_0(x,y)F_0(u,y)d\mu(y)\right)^2\\
    &\ge\frac{\operatorname{Tr}F_0^4}{(1+\mathrm e)\lceil2B\rceil}
        \ge\frac{Q}{16(1+\mathrm e)\lceil2B\rceil}.
 \end{split}
\]
这就证明 (66)。所有分组只在证明中使用。实际热浴仍用末段的真实两票。
此法没有推导出指定四维盒的 \(k\) 值。
