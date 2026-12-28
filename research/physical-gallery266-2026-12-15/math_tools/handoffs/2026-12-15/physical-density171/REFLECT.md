# 一只原圆上的两半作用之差

2026-12-17。ND37–49。这里把 [原输入](../physical-stride168/INPUT.md) 的真实切口用在 [ND12](SUM.md) 上。目标是允许整圆的总作用、甚至它的典型宽度完全无界。下述判据只需要单份原圆上的实标量。它不用辅助钟的模拟，不必实际求出两片硬号，也不用给定切口重抽。

## 1　相同端片的两段

沿时间轴取 \(-L/4,L/4\) 两张完整空间片作切口，记空间片原边为 \(W\)。真号 \(A\) 在 \(-L/8,L/8\) 读取，其平移 \(A'\) 在另半圆读取。把 \(\beta S/\sqrt V\) 分成两份 \(U_+,U_-\)，两切口上的纯空间面各给两侧一半，余面按所属半圆整张分配。尤其切口向两侧出发的时间边在所在半圆内部。写
\[
       Y_1=U_++U_-,\qquad Z_{\rm h}=U_+-U_- .
 \tag{ND37}
\]
给 \(W\) 后，除切口上的公共常量，两半用互不相交的正边变量，权为两段乘积。关于切口的反射固定两片边并将两段互换，时间边取逆，Haar 和面实部不变。所以两份 \(U_+,U_-\) 在给 \(W\) 后**独立同分布**。这一步只用原周期 Wilson 作用。没有把未给切口的两半当作独立场。

由 [B11](../physical-bands140/README.md)，存在 \(W\) 可测的 \(\widehat A\) 满足
\[
 \Pr\{\widehat A\ne A\}\le\Pr\{A'\ne A\}\le C/X,\qquad
   \max_j \Pr\{\widehat A=j\}\le C/X .
 \tag{ND38}
\]
确实给 \(W\) 后 \(A,A'\) 独立，二者相同的条件概率至多 \(A\) 的最大后验。取其最大号，平局按序。证明不要求原号函数关于反射严格不变。下文只用 \(\widehat A\) 给名单命中率作上界，谱投影始终取原 \(A\)。

## 2　直接看半圆差在原点的质量

取 \(0<h\le1\) 固定，实际可取一。记
\[
 J_\pm=\lfloor U_\pm/h\rfloor,\quad
 q_s(W)=\Pr(J_+=s\mid W),\quad
 \kappa(W)=\sum_s q_s(W)^2,\quad
 \kappa=E\kappa(W)=\Pr(J_+=J_-) .
\]
一份真实样本的两数相减就有
\[
 \kappa\le \Pr\{|Z_{\rm h}|\le h\}\le3\kappa .
 \tag{ND39}
\]
右边只用两格号差至多一，按给 \(W\) 的相邻项 Cauchy。给 \(W\) 后，\(J_++J_-\) 每个整数的质量至多 \(\kappa(W)\)，由同一 Cauchy。于是任一长度 \(h\) 的半开区间 \(I\) 都有
\[
    \Pr\{Y_1\in I\mid W\}\le 3\kappa(W).
 \tag{ND40}
\]
确实两个小数部分的和在 \([0,2)\)，给 \(I\) 后整数和至多有三种可能。若区间恰按格位对齐只需两种。两份独立原圆，给 \(W_1,W_2\) 后据另一份平移 \(I\)，得到
\(\Pr\{Y_1+Y_2\in I\mid W_1,W_2\}\le3\min_i\kappa(W_i)\)。

沿用 [ND17–19](SUM.md) 的 \(H=\lfloor(Y_1+Y_2)/h\rfloor\)，\(F_n=\Pr(H=n)\)，\(D_r^H\) 为只读 \(H\) 的最优 \(r\) 项命中率。任意 \(b>0\) 有
\[
 \boxed{\displaystyle
 D_r^H\le C/X+2\Pr\{\kappa(W)> b\}
            +\sum_n\min\{F_n,C r b/X^2\}.}
 \tag{ND41}
\]
先付两份 ND38 的误判。删去 \(\kappa(W_i)>b\) 的切口。在给定 \(W_1,W_2\) 后 \(\widehat A_1,\widehat A_2\) 已知，每个指定整数和的一格至多有 \(3b\) 条件质量。再对两个独立切口积分，每对指定异号付两种次序及最多 \(C/X^2\) 的切口质量。最后允许名单随 \(n\) 任意变化。这一步只对格号积分，未除以可能很小的 \(F_n\)。

若只读单份的 \(Y_1\)，令 \(N_\eta\) 为能覆盖单份概率 \(1-\eta\) 的最少**连续**格箱数。在两份都命中的事件上 \(H\) 至多落入 \(2N_\eta\) 个箱。因此取 \(b=\kappa/\eta\)，得
\[
 \boxed{\displaystyle
 D_r \le C\left(X^{-1}+\eta+
               \frac{r\,N_\eta\kappa}{\eta X^2}\right)
                   +e^{-c\beta V},\qquad 0<\eta<1/2 .}
 \tag{ND42}
\]
用的是 ND18 的 \(D_r\le C D_r^H+e^{-c\beta V}\)。也可把 \(2N_\eta\) 换成任意高概率单份格集与自身的和集基数的两倍，或直接用高概率的 \(H\) 格集大小。给高概率的 \(H\) 格集可用单份实标量分布作普通卷积。

**结果。** 给定 \(0<\epsilon,\alpha<1\)，先取足够小的固定 \(\eta=\eta(\epsilon)>0\)，再取固定的 \(D_{\epsilon,\alpha}\) 足够大。由 ND12，在概率至少 \(1-\epsilon\) 的壳上，真号在同一壳的共同投影下端 \(1-\alpha\) 所在维数至少为
\[
 \boxed{\displaystyle
 s_\alpha(Y)\ \ge\
 \left\lfloor c_\epsilon\frac{X^2}
             {1+N_\eta\,\Pr(|Z_{\rm h}|\le h)}\right\rfloor,
       \qquad d=D_{\epsilon,\alpha}/(XL^2\log X).}
 \tag{ND43}
\]
故以下两项均不加比热上端。

* 若任意足够小的固定 \(\eta\) 均有
\(N_\eta\,\Pr(|Z_{\rm h}|\le h)=O_\eta(X)\)，得到典型同壳 \(\Omega_{\epsilon,\alpha}(X)\) 个共同方向。
* 把右端换为 \(O_\eta(1)\)，得到 \(\Omega_{\epsilon,\alpha}(X^2)\)。即使 \(N_\eta\) 超过 \(X\) 的每个固定幂，只要两半差在一格内的概率成反比减小，结论仍成立。

阻碍也可反看。若 \(dD_*\to\infty\) 时在固定概率 \(\xi>0\) 的壳上 \(s_\alpha(Y)\le r\) 且 \(1\le r=o(X)\)，则对任何充分小的固定 \(\eta\) 有
\[
 N_\eta\,\Pr(|Z_{\rm h}|\le h)\ge c_\xi X^2/r\gg X .
 \tag{ND44}
\]
更准确地由 ND41，任意去掉足够小固定概率的切口以后，在剩下的切口上 \(\kappa(W)\) 的本质上确界仍至少 \(c_\xi X^2/(rN_\eta)\)。甚至存在固定概率的切口满足这个量级的下端，调小 \(c_\xi\) 即可。因而短名单不能仅靠一小撮异常切口中的高尖峰。

## 3　保留所有质量档的另一只标量检验

仍读一只原圆上的 \(J_+,J_-\)，记 \(a_s=\Pr(J_+=s)\)。给定格集 \(D\subset\mathbb Z\)，置
\[
        \mathcal T_D=\sum_{s\in D:\ a_s>0}
                   \frac{\Pr(J_+=J_-=s)}{a_s}.
 \tag{ND45}
\]
这是两半条件期望算子在这些归一格箱指示上的对角和。按 \(W\) 作条件，分子等于 \(E q_s(W)^2\)。若 \(\sum_{s\notin D} a_s\le\eta\)，则对任意 \(R>0\)
\[
 \Pr\{J_+\notin D\ \text{或}\ q_{J_+}(W)>R a_{J_+}\}
       \le \eta+\mathcal T_D/R .
\]
两份共四半，真实 \(H\) 与这四个整数的和相差 \(0,1,2,3\) 之一。删去四个例外，在给两个切口后，各半格概率可逐一用 \(R a_s\) 上控。用 \(\widehat A_i\) 替代原号，名单最多扩成四倍。对两个切口积分，剩下的 \(\prod_{l=1}^4 a_{s_l}\) 已和切口独立，其总和为一。于是
\[
       D_r^H\le C/X+4\eta+4\mathcal T_D/R+C R^4 r/X^2 .
 \tag{ND46}
\]
只要求高质量的格集上 \(\mathcal T_D=O_\eta(X^{1/4})\)，取 \(R\) 为 \((1+\mathcal T_D)/\eta\) 就给出同壳线性下端。有界时仍给二次下端。这张表不需要箱数或任何能量宽度。不按概率删去稀有箱可能使对角和过大。半圆差检验与此对角和检验可分别取较好的一个。

只用一维半圆能量的两份**边缘**和一维**差值**仍有一个常用的分档法。若 \(D\) 上 \(a_s\ge a>0\)，则 \(\mathcal T_D\le\Pr(|Z_{\rm h}|\le h)/a\)。这不要求测整张二元柱表。若直接算 ND45，可用半圆同箱事件将单份样本分档，原律和分母均不改变。

## 4　取限时哪些风险仍在

1. 使用的切口到原号片有真实 \(L/8\) 的间隔，二分只在给切口后成立。\(Z_{\rm h}\) 的两段有共有边界，边界纯空间面的两份半权在差里抵消。整圆涨落很大也可能来自两半共同的切口依赖量，本页没有从反射正性推出 ND43 的小分母。没有在不同物理层间传递无界二阶矩。
2. 若希望换成实值的一维读法，沿 \(Y_1\) 的任意长度 \(B\ge h\) 区间可用至多 \(\lceil B/h\rceil+1\) 个连续格箱覆盖，\(Z_{\rm h}\) 只查 \([-h,h]\)。这给出
\[
 \Pr(|Y_1-a|\le B)\ge 1-\eta,\qquad
 (1+B/h)\Pr(|Z_{\rm h}|\le h)\le C_\eta X^\gamma
 \quad\Longrightarrow\quad s_\alpha\gtrsim_{\epsilon,\alpha} X^{2-\gamma}
 \tag{ND47}
\]
的同壳充分条件，\(0\le\gamma\le1\)，\(\eta\) 按 ND43 取。所有真正的物理形状与 \(\beta\) 固定在原历史。
3. 一个有用的反向例是让切口给出共同变量 \(T\)，两半为 \(U_\pm=T+G_\pm\)，给定 \(T\) 后 \(G_\pm\) 独立中心高斯，方差 \(v\ge1\)。取 \(h=1\)，则
\[
 \Pr\{|Z_{\rm h}|\le1\}=\operatorname{erf}(1/(2\sqrt v))
                 \asymp v^{-1/2}.
 \tag{ND48}
\]
若高概率下 \(T\) 的宽度为 \(O_\eta(X^\gamma\sqrt v)\)，便有 ND47。特别条件方差可以任意大。反过来 \(v\) 固定，\(T\) 取间隔很大的整数且每个无序二项和均不同，便可能几乎读出号对。详见 [反例](AUDIT.md)。
4. 若有一维反集中输入使
\[
     \Pr(|Z_{\rm h}|\le1)
       \le \frac{C}{1+\sqrt{\operatorname{Var}(Z_{\rm h})}},
 \tag{ND49}
\]
则只需
\((1+\sqrt{\operatorname{Var}(Y_1)})/(1+\sqrt{\operatorname{Var}(Z_{\rm h})})
       =O(X^\gamma)\) 即给 ND47。确实 Chebyshev 给第一项的区间。两半给 \(W\) 后独立同分布，故
\(\operatorname{Var}(Z_{\rm h})=2 E\operatorname{Var}(U_+\mid W)\)，
\(\operatorname{Var}(Y_1)-\operatorname{Var}(Z_{\rm h})=4\operatorname{Var}(E[U_+\mid W])\)。
ND49 需要实证或额外证明，单有条件方差的平均下端不够。原目标的最短静态反查可直接用 ND43，避开 ND49。

