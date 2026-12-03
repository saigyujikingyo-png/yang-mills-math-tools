# 单球条件热浴的锐公共常数

令 \(\mu_b\) 是单位三球上相对 Haar 密度正比于 \(e^{bz}\) 的概率测度，\(b\ge0,\ z\) 为第一坐标。原 Wilson 单边给定外部后正属此类，b 是真实六钉和的模。以下写负生成元的第一个正本征值为 \(\lambda_b\)。有
\[
 \boxed{\ \lambda_b\ge 3+\min(b^2/16,b/4).\ }                    \tag{3}
\]
因此 Poincaré 常数统一为 \(1/3\) 即可，在 \(b=0\) 取等。对大 b 还可用 \(1/(5/4+\sqrt{35}b/8)\)。这里不把局部更新本征值解释为规范理论质量。

## 两个一维问题

写 \(s=1-z^2\)。按横向单位二球谐分解，阶 l 的径向生成元为
\[
 L_l=s\partial_z^2+(bs-3z)\partial_z-l(l+1)/s ,
 \qquad \text{权为 }s^{1/2}e^{bz}.
\]
非恒定的 l=0 光滑本征函数求导后满足
\[
 [-\mathcal A+3+2bz]v=\lambda v,\qquad
       \mathcal A=s\partial_z^2+(bs-5z)\partial_z.
\]
l=1 用 \(f(z)=\sqrt s\,v(z)\)，得到 \([-\mathcal A+3+bz]v=\lambda v\)。其余角阶由径向 Rayleigh 商中角势单调性控制。地面无边界且椭圆，取光滑本征函数足够。两种 v 都以 \(s^{3/2}e^{bz}\) 计，端点正则。角阶较高的径向函数也在一阶的形式域内。

## 一个正函数同时比较

取 \(c=1,2\)，任意 \(0\le\gamma\le1/4\)，
\[
 \alpha=\frac{c-2\gamma}{5-4\gamma},\qquad
 \psi=e^{-\alpha bz}s^{-\gamma}.
\]
代入可消去全部一次 bz 项，得到
\[
 \frac{(-\mathcal A+3+cbz)\psi}{\psi}
 =3+\alpha(1-\alpha)b^2s-2\gamma+(6\gamma-4\gamma^2)z^2/s .
\]
把 v 写成 \(\psi(v/\psi)\) 后分部积分，二次型扣掉上述比值乘 \(v^2\) 的积分恰为 \(s\psi^2|(v/\psi)'|^2\) 的积分。端点项含 \(s^{5/2}v^2\psi'/\psi=O(s^{3/2})\)，为零。这给点态下界。

因为 \(1/8\le\alpha\le2/5\)，有 \(\alpha(1-\alpha)\ge7/64\)。当 \(0\le b\le4\) 时取 \(\gamma=b^2/64\)。超过 3 的部分至少为
\[
     \frac{b^2}{64}(7s-2+5z^2/s)\ge\frac{b^2}{64}(2\sqrt{35}-7)
                                         \ge b^2/16.
\]
当 \(b\ge4\) 时取 \(\gamma=1/4\)，得到
\[
 3+\tfrac7{64}b^2s-\tfrac12+\tfrac54 z^2/s
              \ge 5/4+\sqrt{35}b/8\ge3+b/4.
\]
有外场混合时每个条件律的方差界不自动传给混合律的总方差。张量化只用于给定全外部后互不共面的原空间边。[sphere.py](sphere.py) 以有理值检验径向变换、势函数等式与正下端。
