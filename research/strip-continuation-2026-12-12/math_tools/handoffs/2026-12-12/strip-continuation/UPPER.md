# 用较宽的真实删片控制一格损失

## 1　同一中心时长的锐上端

固定同一原空间、同一转移和裸参数。记 \(S\) 为对数热迹，\(0<h<\tau\)，
\[
 J(h)=S(\tau-h)+S(\tau+h)-2S(\tau),\qquad
 A(h)=\operatorname{arcosh} e^{J(h)/2}.
\]
当 \(0<a\le h\) 时，
\[
 \boxed{\displaystyle
  \sqrt{S''(\tau)}\le\frac{A(a)}a\le \frac{A(h)}h,\qquad
  J(a)\le 2\log\cosh\!\left(\frac ah A(h)\right)
          \le \frac {a^2}{h^2}A(h)^2.}                              \tag{42}
\]
本页的 \(a\) 可取原格距。原来总长 \(R\) 上的单格删除取 \(\tau=R-a\)。

证明。令 \(X\) 是热权 \(\nu_\tau\) 下的能量。选 \(c\) 满足
\[
  c=\frac{S(\tau-h)-S(\tau+h)}{2h},\qquad
  E e^{h(X-c)}=E e^{-h(X-c)}=e^{J(h)/2}.
\]
由算术几何均值比较及 Jensen，
\[
 e^{J(a)/2}\le E\cosh(a(X-c))\le
  \cosh\!\left(\frac ah\operatorname{arcosh} E\cosh(h(X-c))\right).
\]
第二步用 \(z\mapsto\cosh(q\operatorname{arcosh}z)\) 在 \(z\ge1,\ 0\le q\le1\) 上凹。写 \(z=\cosh x\)，导数为 \(q\sinh(qx)/\sinh x\)，递减性是 \(q\tanh x\le \tanh(qx)\)。让左步长趋零，使用 \(A(a)^2/a^2\to S''(\tau)\)。最后一项从 \(\tanh x\le x\) 积分得到。这里 \(S''\) 按同一格转移的实谱幂理解。任何按步线性的归一都消失。

两能级在 \(\nu_\tau\) 中各占一半，就有 \(A(h)=h|E_1-E_2|/2\)，两层的锐比较取等。例如基态单重、激发重数 \(d\ge2\)，间隔 \(\log d/\tau\)，可用 \(d+1\) 点完全平均投影与其补空间构成逐项正核。**三个时长必须同中心**。下述例子说明，仅对准最右端会失去步长平方。取 \(\tau=R\) 时两能级等权，固定 \(0<h<R/2\)，取 \(a=R/n\)，\(\log d\sim n\)。这时同右端的 \(S(R)+S(R-2a)-2S(R-a)\) 趋于严格正常数，而 \(S(R)+S(R-2h)-2S(R-h)\) 趋于 \(\log2\)。这是变化谱族的反例，未用于 Wilson 参数外推。

## 2　直接接有界两标签

对真实格令 \((\tau+h)/a\) 为偶数，\(h/a=k\) 为正整数，\(\tau-h\ge2a\)。在时长 \(\tau+h\) 的两臂各把 \(k+1\) 步并成一步，消去其中的 \(k\) 张磁片。每个空间边改用一张跨 \(k+1\) 步的时间长方形，每根顶点时间链保留其有序乘积。逐步应用 Haar 不变性复出 [SEWING (39)](SEWING.md)。因此只须同一混合律下有
\[
 \operatorname{Cov}(u,\Theta u)\le U,\qquad \pi_{01}\ge p>0
 \quad\Longrightarrow\quad
 S''(\tau),\ \frac{J(a)}{a^2}
          \le \frac1{h^2}\operatorname{arsinh}^2(\sqrt U/p).        \tag{43}
\]
在 \(R/a\) 为偶数时，可取奇数 \(k\) 来保留 \(\tau=R-a\) 的格点布局。\(h>a\) 要用比 \(R\) 更长的圆，或从一开始就将目标放在更短的圆内。若 \(h\) 固定为物理时长，插入只涉及一层空间边的延长矩形，但消去的原面和中间磁片会随 \(1/a\) 增长。真正的难处仍是 \(U/p^2\) 的低温上界。单独给标签有界性不能保证这一点。

## 3　不要求环带试词精确中心化的检验

固定一条臂及标签混合律，\(E\) 为共同两端，\(u\) 为该臂的有界标签条件概率。任选保该臂给定 \(E\) 的真实条件律的核 \(K_0,\ldots,K_b\)，各核可不同。对任意平方可积函数 \(h_j\) 和预定实数 \(d_j\)，令
\[
   W=K_0u-\sum_jd_j(I-K_j)h_j,\qquad E[W\mid E]=E[u\mid E].
\]
于是
\[
 \operatorname{Cov}(u,\Theta u)
 \le \operatorname{Var}(K_0 u)-2d^*B+d^*Gd,\qquad
 B_j=\langle K_0 u,(I-K_j)h_j\rangle,\quad
 G_{ij}=\langle(I-K_i)h_i,(I-K_j)h_j\rangle .                       \tag{44}
\]
同源的全交叉必须保留。总体下确界是 \(\operatorname{Var}(K_0u)-B^*G^\dagger B\)，因为 \(Gd=0\) 蕴含 \(B^*d=0\)。核无须自伴，无须理想独立刷新。\(K_0\) 可在内层 \(D\) 固定时更新中段。只要给 \(E\) 的条件律保持，其他 \(K_j\) 也可以改变 \(D\)。若所有核都钉住 \(D\) 且保该条件律，(44) 的下确界仍至少为 \(\operatorname{Var}(E[u\mid D])\)。用此类更新无法从最内层继续扣除。

实施时先抽真实 \(Q_r\) 的根场，给同一根作两次独立分支。每支分别估 \(K_0u\) 和 \((I-K_j)h_j\)，第二项可取 \(h_j(\text{根})-h_j(\text{更新后})\)。左右分支取同一线性组合后交乘，期望为 \(E W^2\)。同支内可以共用随机数，跨支须独立，均值平方用另一独立根或联合下端。训练确定 \(d\) 后另作验收，或给整个矩阵联合包围。不得将一支的原始观测自乘当作这一交乘。对混合标签不可只在未修改的原作用下热浴而忽略权重。该上端可与 (41) 分开取小，不能重复扣同一部分。

[upper.py](upper.py) 在二维空间 \(2\times2\) 周期 \(\mathbb Z_2\) Wilson 格上枚举规范轨道、真实时间键与删片，包含磁权。另作同中心取等与同右端失败检查，并以有限状态的条件更新直接核对 (44) 的交叉和奇异成本。代码用于核验代数，未提供四维连续极限的一致上端。
