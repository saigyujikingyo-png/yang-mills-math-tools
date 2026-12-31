# 给同一份原记录后的整段条件热律

沿 [原律与面力](Charge.md) (2)–(9)。以下取一组，省略下标 \(i\)。定义 \(A=Y R^{-1}\) 的方向 \(Z=A/|A|\)。由 (4) 它逐场存在。角为 \(\theta\) 时单位三球的不可约字符除维数记为
\[
 \varphi_j(\theta)=\frac{\sin((j+1)\theta)}{(j+1)\sin\theta},\qquad
 \lambda_j=j(j+2),\quad j=0,1,\ldots .
\]
\(k_\tau\) 是以概率 Haar 为底、生成元为 \(\Delta/2\) 的热密度，乘子 \(e^{-\lambda_j\tau/2}\)。所有估计使用实际给定的 \(O\)，没有将多份外部换成独立副本。

## 1　陈述

固定 \(0<T<\infty\)，\(r\ge0\) 为整数。存在绝对小常数 \(\delta_*>0\)。若 \(q\ge q_r,\ \beta\ge\beta_0,\ 0<\tau=qd\le T\)，则在所有满足 \(\bar\delta\le\delta_*\) 的记录上，方向 \(Z\) 有条件密度 \(p_O\)，且
\[
 \boxed{\qquad
 \tau^{(3+r)/2}\|\nabla^r(p_O-k_\tau)\|_\infty
       \le C_{r,T}\left(\bar\delta+q^{-1}\right).
 \qquad}                                                        \tag{14}
\]
导数取任意固定的单位不变方向乘积。\(Z\) 在根点共轭变换，条件分布为中心律。原两端框架中 \(Y/|Y|\) 的条件律须右乘实际的 \(R\)。任意给 \(O\) 后施加的已知左、右框架旋转也必须带到目标热核上。

由 (8)，\(\bar\delta\le C/\beta\) 的好记录概率至少 \(1-e^{-qm}\)。另有
\[
 E\,{\rm TV}\big(\mathcal L(Z\mid O),k_\tau\big)
       \le C_T(\beta^{-1}+q^{-1})^{2/5}.                          \tag{15}
\]
当 \(\tau_0\le\tau\le T\) 且 \(\tau_0>0\)，右端改进为 \(C_{\tau_0,T}(\beta^{-1}+d)\)。同一正紧区间、\(\beta\) 充分大且 \(\bar\delta\le C/\beta\) 的记录上，两向 KL 之和至多 \(C_{\tau_0,T}(\beta^{-1}+d)^2\)。未给全部记录的反向 KL 作平均。固定多组符合 (2) 整体不共面要求的不同选键或同一组的互不交时间段，给同一份 \(O\) 后可用乘积核，TV 相加。若读重叠时间段，要先切成共同的不交增量，按原序复用。

## 2　低频精确到四阶余项

令 \(Z_t=(1+X_t)/\sqrt{1+|X_t|^2}\)。条件中心性及 (9) 给第 \(j\) 阶系数为 \(\prod_t b_{jt}\) 乘恒等矩阵，其中
\[
                  b_{jt}=E[\varphi_j(\arctan |X_t|)\mid O].
\]
这是保留先后的群卷积。系数为纯量以后才可交换。由
\(\varphi_j(\theta)=(j+1)^{-1}\sum_{l=0}^j\cos((j-2l)\theta)\)，
平均平方频率为 \(\lambda_j/3\)，四次余项至多 \(C\lambda_j^2\theta^4\)。又 \(|(\arctan v)^2-v^2|\le C v^4\) 于 \(0\le v\le1\)，故 (7) 给
\[
 |b_{jt}-e^{-\lambda_j d/2}|
     \le C\big(\lambda_j d\delta_t+\lambda_j^2d^2\big),\qquad j\ge1 .
 \tag{16}
\]
原场每个采样层都可用此式。

在 \(\delta_t\le1/4\) 的层，(7) 与 Cauchy 给固定概率的区间
\[
             c_0\sqrt d\le |X_t|\le C_0\sqrt d.
\]
确实 \(E|X_t|^2\ge9d/4\)，平方变量低于 \(d\) 的贡献至多 \(d\)，高于 \(C_0^2d\) 的贡献至多 \(Cd/C_0^2\)。在中间用其上端转成概率。对 \(0<\theta\le\theta_0\) 且 \(\theta_0\) 充分小，有
\[
 |\varphi_j(\theta)|\le 1-c\min(\lambda_j\theta^2,1),\qquad j\ge1 .
\]
当 \(j\theta\le1\) 用余弦平均和 \(1-\cos x\ge c x^2\)。其余由 \(\sup_{v\ge1}|\sin v|/v<1\) 及 \(\theta/\sin\theta\to1\)。故在这些层
\[
            |b_{jt}|\le \exp[-c\min(\lambda_j d,1)] .             \tag{17}
\]
取 \(\delta_*=1/16\) 则至少 \(3q/4\) 层满足该条件。

## 3　高频尾与增长点数

仅用 (17) 不能对全部表示求和。下面证明对每个 \(\delta_t\le1/4\) 的层，
\[
     E[|X_t|^{-1}\mid O]\le C/\sqrt d,\qquad
            |b_{jt}|\le C/((j+1)\sqrt d).                         \tag{18}
\]
由 \(s_e\ge c_e\)，至少半数选点有 \(s_e\ge1/2\)。以下可忽略已知共轭。对这些单键，(6) 的角密度计算再用
\(\int_0^\pi \sin\theta\,e^{-b(1-\cos\theta)}\,d\theta\le C/(1+b)\)
得 \(E[|F_e|^{-1}\mid O]\le C\sqrt\beta\)。同一角密度在
\([(1+b)^{-1/2},2(1+b)^{-1/2}]\) 的质量有绝对正下端，故 \(|F_e|\asymp1/\sqrt\beta\) 的条件概率有固定正下端。

条件三维特征函数为
\[
       \psi_e(\xi)=E[\sin(|\xi||F_e|)/(|\xi||F_e|)\mid O].
\]
由 \(1-|\sin v/v|\ge c\min(v^2,1)\) 和上面的倒数矩，
\[
 |\psi_e(\xi)|\le
 \min\big\{\exp[-c\min(|\xi|^2/\beta,1)],\,C\sqrt\beta/|\xi|\big\}.
\]
若 \(m\ge 20\)，对和 \(B=\sum_{e\in C_t}T_{te}F_eT_{te}^{-1}\) 的特征函数在 \(|\xi|\le\sqrt\beta\) 积分至多 \(C(\beta/m)^{3/2}\)。在补集保留四个好点用第二上端，其余好点用第一上端，积分至多 \(C\beta^{3/2}e^{-cm}\)。其它点仅用一。Fourier 反演后 \(X_t=B/m\) 的密度至多 \(C(\beta m)^{3/2}\)。半径 \(\sqrt d\) 内按这个上端积分 \(1/|x|\)，外面直接用 \(1/\sqrt d\)。若 \(m<20\)，只需一个好点，因球面平均
\[
          \int_{S^2}|y+r\omega|^{-1}d\nu(\omega)
                   =1/\max(|y|,r)
\]
由极坐标直接积分，故可用 \(mC\sqrt\beta\)。字符分母 \(\sin(\arctan |X_t|)\ge |X_t|/\sqrt2\) 给 (18) 第二式。

## 4　求和与反向检查

在 \(\lambda_jd\le1\)，用 (16) 逐项替换。每项扣除自己后，其余好层和已替换的理想因子仍至少 \(3q/4-1\) 个，(17) 给
\[
 \left|\prod_t b_{jt}-e^{-\lambda_j\tau/2}\right|
  \le C e^{-c\lambda_j\tau}
       \left(\lambda_j\tau\bar\delta+\lambda_j^2\tau^2/q\right).     \tag{19}
\]
高频 \(\lambda_jd>1\) 留 \(r+4\) 个好层用 (18)，其余用 (17)，得
\[
 \sum_{\lambda_jd>1}(j+1)^{2+r}\left|\prod_t b_{jt}\right|
      \le C_r e^{-cq} d^{-(3+r)/2}.
\]
确实尾和剩 \(\sum_{j+1\gtrsim d^{-1/2}}(j+1)^{-2}\le C\sqrt d\)。取 \(q\ge4(r+4)\) 即够。理想高频尾有同阶上端。按 [#288 D1 后的反演](../physical-tube288/Density.md) 计权 \((j+1)^{2+r}\)，(19) 的和至多 \(C_{r,T}\tau^{-(3+r)/2}(\bar\delta+q^{-1})\)，高频乘尺度后是 \(C_r q^{(3+r)/2}e^{-cq}\)。这就证明 (14)。

由 \(1-E[\Re Z\mid O]\le C qd\) 及热核的基本系数，两个律在角半径 \(B\sqrt\tau\) 外的质量均至多 \(C/B^2\)。前式只用 \(\varphi_1(\theta)=\cos\theta\) 和 \(1-\prod a_t\le\sum(1-a_t)\) 于 \(a_t\in[0,1]\)。球内用 (14) 与体积，费用 \(C B^3(\bar\delta+1/q)\)，取 \(B=(\bar\delta+1/q)^{-1/5}\)，坏记录用一，即 (15)。正紧热时间直接用 (14)。此时热核有统一正下端，见 [#288 D2](../physical-tube288/Density.md)。在好记录上 \(p_O\) 也有同样下端的一半。由 \((x-y)\log(x/y)\le (x-y)^2/\min(x,y)\) 得双向熵界。

若只要 \(\tau\ge\tau_0>0\) 而不设上端，(19) 求和中的多项式可由指数吸收，取 \(\tau\ge1\) 时可将 (14) 的未缩放右端改为 \(C_r e^{-c\tau}(\bar\delta+d)\)。高频上端仍有 \(e^{-cq}d^{-(3+r)/2}\)，由 \(q=\tau/d\) 吸收。因而单位方向在更长实测时长上饱和到 Haar。此改进仅对方向。原多项式有 (4) 的模损失，不能把任意长时刻饱和自动移给它。
