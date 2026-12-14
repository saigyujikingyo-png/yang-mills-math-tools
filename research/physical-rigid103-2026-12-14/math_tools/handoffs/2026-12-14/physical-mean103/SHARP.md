# 一次一元多项式修正

沿用 [平滑三角式](MEAN.md) 的记号，保留其中 (2)、(3)、(5) 和 \(I=n/6,\ L=I/2\)。
本页把常数降为
\[
 \boxed{\quad n\le\frac{832\log 2-201}{7}K^2(K-1)<54K^2(K-1).\quad}                  \tag{6}
\]
所以对 \(N\) 个互异正整数 \(m_j\)，有
\[
             -\min_x\sum_{j=1}^N\cos(m_jx)>\frac{N^{1/3}}6 .
\]
第二式用 \(2N=n,\ K=-2\min_x\sum_j\cos(m_jx)\)。

## 1　分部积分

固定 \(s\)，令
\[
 b=B/R,\qquad a=|b|,\qquad d=D/R,\qquad r=s B'/R.
\]
有 \(0\le a,d\le1\)。由于 \(s B'=W-U,\ |B|\le W-U/2\)，有 \(r\ge2a-1+d\)。
取奇函数 \(\Psi(b)=b^3(1+4|b|)/15\)。其一阶导数为
\(a^2(3+16a)/15\ge0\)。周期积分消去
\[
        s\partial_x\big(R^2\Psi(b)\big)
         =R^2\big(2b\Psi(b)+(r-b^2)\Psi'(b)\big).
\]
把 \(r\) 换成下界，上式右侧至少为
\[
        B^2\left(a^2-\frac13+\frac{H(a,d)}{15}\right),\qquad
 H(a,d)=2(1-a)(1-2a)^2+(3+16a)d.
\]
这个多项式等式在 \(B=0\) 处也连续成立。于是
\[
 J_s\le I_s/3-\frac1{15}\int B^2 H(a,d).
\]
对每个 \(0\le a\le1\)，有
\[
 H(a,d)\ge\min(8d,1+4d).
\]
对固定 \(a\) 两边分别是仿射与分段仿射函数，只须核 \(d=0,1/4,1\) 三点。
第一点显然，末点 \(H(a,1)-5=6a+16a^2-8a^3\ge0\)。
中点若 \(a\ge1/2\) 仅用 \((3+16a)/4\ge2\)。若 \(a\le1/2\)，
\(H(a,1/4)-2=12(a-1/4)^2+4a^2(1-2a)\ge0\)。

## 2　代回尺度不等式

令
\[
 v(d)=d-\frac{\min(8d,1+4d)}{45}
     =\frac{37d+(4d-1)_+}{45}.
\]
由 (3)，\(X_s\ge 8I_s/9-\int B^2 v(d)\)。将 (2) 乘 \(ds/s\) 沿全尺度积分得
\[
          \frac5{36} I\le\iint B^2 v(d).
\]
令 \(\epsilon=v(1/16)=37/720\)。由 (5) 用
\(h(w)=[v(D/(w+D))-\epsilon]_+\) 得
\[
 \frac7{80}\frac n6
 \le \frac{KD}{2}\int_{1/16}^1\frac{v(d)-\epsilon}{d^2}\,dd
 =\frac{KD}{90}\left(156\log2-\frac{603}{16}\right).
\]
换元用 \(w=D(d^{-1}-1)\) 且 \(D>0\)，后者在 [原式 (4)](MEAN.md) 已证。
三项原函数分别来自 \(37\log16,\ 4\log4-3,\ -37\cdot15/16\)。
整理即 (6)，用 \(\log2<694/1000\) 足够。
