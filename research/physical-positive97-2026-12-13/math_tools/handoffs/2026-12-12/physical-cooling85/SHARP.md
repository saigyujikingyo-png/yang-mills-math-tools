# 四个正热解释同时达到一阶上端

[第 84 轮的四轴例](../physical-density84/FOUR.md)给出 \(t^{-3}\)。本页给出达到 [COOL (8)–(14)](COOL.md) 次数的例子。即使要求四轴置换、每轴的严格正核、唯一真空、有序离散谱和每个固定形状上的实解析性，单看矩形配分仍允许 \(t^{-1}\)。

## 1　两周期等式

记
\[
  \theta_l(s)=l^{-1}\sum_{n\in\mathbb Z}
       \exp[-s(2\pi(n+1/2)/l)^2],\qquad
  \theta_\infty(s)=(4\pi s)^{-1/2}.
\]
取
\[
 \begin{split}
 \log D(u,v)&=\frac{uv}{2}\int_0^\infty
    [\theta_\infty(s)^2-\theta_u(s)\theta_v(s)]\,\frac{ds}{s}\\
 &= \frac{\pi u}{12v}+F(u/v),\qquad
 F(q)=2\sum_{j\ge0}\log(1+\exp[-(2j+1)\pi q]).                    \tag{15}
 \end{split}
\]
第一行在 \(u,v>0\) 对称，故第二行给出 \(D(u,v)=D(v,u)\)。证明与四轴例一样。用高斯的交错周期和，先把差拆成
\(\theta_\infty(\theta_\infty-\theta_v)+(\theta_\infty-\theta_u)\theta_v\)。
第一项用 \(\sum_{k\ge1}(-1)^{k-1}/k^2=\pi^2/12\) 逐项积分，第二项按 \(\theta_v\) 的各能量积分，给出 \(F\)。非零周期最小能为正，双和绝对可积。因此
\(F(q)=\pi(q^{-1}-q)/12+F(1/q)\)，且 \(F(q)\le C/q\)，当 \(q\ge1\) 时 \(F(q)\le C e^{-\pi q}\)。记 \(H(q)=F(q)-qF'(q)\)，同样有 \(H(q)\le C'/q\)。

## 2　四维形状

选择单位后，给定同一个四轴表
\[
       Z(l_1,l_2,l_3,l_4)=
          \prod_{i=1}^4 D\!\left(l_i,\prod_{k\ne i}l_k\right).      \tag{16}
\]
用 (15) 的对称性，总可把包含当前时间 \(t\) 的参数放在第一位置，另外一个参数独立于 \(t\)。对任意有限横截面 \({\bf L}=(x,y,z)\)，\(V=xyz\)，有
\[
 \begin{split}
 B({\bf L})&=\frac{\pi}{12}\left(\frac1V+\sum_{l\in{\bf L}}\frac{V}{l^2}\right),\\
 S_{\bf L}(t)&=F(t/V)+\sum_{l\in{\bf L}} F(tV/l^2).                \tag{17}
 \end{split}
\]
每个方向都有一份严格正可逆的独立公平号转移。每个 \(q=t/\ell\) 的因子使用能量 \((2j+1)\pi/\ell\) 的两个独立号，期望核为 \(1+e^{-tE}ss'\)，\(s,s'\in\{-1,1\}\)。对这一轴全部号取乘积，乘 \(e^{tB}\)。乘积核在任何正时具有正下界，有限号乘积的正交基使迹恰为 (16)。每个有限形状只有一个真空。

当 \(x,y,z\ge l_0\) 时，\(H_{\bf L}(t)\le C_{l_0}V/t\)，因为
\(\sum l^2/V^2=\sum_{i<j}(L_iL_j)^{-2}\le3l_0^{-4}\)。\(p_\infty=0\)，且
\[
    e_p(t)=\lim_{\min L_i\to\infty}\frac{S_{\bf L}(t)}{V}
               =\frac{\pi}{12t},\qquad
      J_R(R/2)=\frac{\pi}{18}R^2+o(R^2).                         \tag{18}
\]
最后一项来自 \(2+2/3-2=2/3\)，立方横截面下其它三份的自变量为 \(tR\)，在三项中均趋于无限。\(\lim H_{\bf L}(t)/V=\pi/(6t)\)，故零温剩余熵密度为零，正指数仍不可得。若需部分微观对照的 \(t^{-3}\) 高温领项，可把 (16) 再乘第 84 轮的四维例，各轴取独立乘积，低温次数不变。

## 3　数态与相关

取小 \(u>0\)。第一组中所有能量不超过 \(\sqrt u\) 的号，数目为 \((1/\pi+o(1))\sqrt u\,V\)，即使全部选取，总能量也小于 \(uV\)。所以 (14) 中的 \(\sqrt u\) 不能改成 \(o(\sqrt u)\)。若用第 84 轮的[能量密度换算](../physical-audit84/COUNT.md)之 (A62)–(A63)，对 \(v=\pi/(12t^2)\) 可得极限恰为 \(2\sqrt{\pi v/12}\)。这由显式 \(e_p(t)\) 可微及两个邻温的指数尾直接给出。

在第一组上读能量不超过 1 的号，数目为 \(M\)。令 \(A=\sin(M^{-1/2}\sum_{j\le M}s_j)\)。在真空中是有界均值零读数。利用 \(2\sin a\sin b=\cos(a-b)-\cos(a+b)\)，固定 \(t>0\) 先扩盒，
\[
 \lim \langle A,T_t A\rangle
     =e^{-1}\sinh\!\left(\int_0^1 e^{-t x}\,dx\right)
                   \sim\frac1{e\,t} .
\]
这里 \(T_t\) 已除真空因子。该读数只用来说明存在有界无隙方向，未给它构造固定局域时空支架。还有一个限制。若把四根轴一同缩至 \(\ell\downarrow0\)，则
\(S_{\ell,\ell,\ell}(\ell)=F(1/\ell^2)+3F(\ell^2)\sim\pi/(4\ell^2)\)。这超过[第 84 轮联合短时界 (U1)](../physical-axis84/UV.md)允许的任意固定次对数。这里只证明固定正下限的形状输入在低温端不能单独提高次数。

(16) 有四个共同的热迹解释，未构造一个共同的四维局域原作用，也没有 Wilson 的规范群、时空平移关系或指定物理场。
