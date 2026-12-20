# 回返段正反各取一次，保留方差余项

沿用 [DURATION](../physical-balance92/DURATION.md) 的记号，固定 \(x,y\)。
设联合更新 \(P\) 可逆遍历，\(H=\mathbf1_- - R\mathbf1_+\)。
用 \(\sigma_H\) 表示 \(P\) 对 \(H\) 的谱测度。
只要
\[
    \mathcal E_H=\int_{[-1,1)}\frac{1+t}{1-t}\,d\sigma_H(t)<\infty ,
\]
则 (59)–(60) 仍成立，取 \(\tau_H=\mathcal E_H/R\)。
本条件弱于要求 Poisson 方程有 \(L^2\) 解。

## 正反两项

从 \(\nu=\pi(\cdot\mid+)\) 起步，\(\tau=\tau_n\) 是第 \(n\) 次回正。
可逆性保证停止路径和反向路径同律。确实在 \(\tau=m\) 时，两端都正，
内部恰有 \(n-1\) 个正号，这个条件在反转下不变。
给定任意实 \(F\in L^2(\pi)\)，写
\[
 \begin{split}
 M_+&=\sum_{j=1}^{\tau}[F(X_j)-PF(X_{j-1})],\\
 M_-&=\sum_{j=1}^{\tau}[F(X_{j-1})-PF(X_j)].
 \end{split}
\]
两者同分布。由步前占用恒等式，正向的鞅平方和为
\[
  \mathbb E_\nu M_+^2=n(1+R)\langle F,(I-P^2)F\rangle_\pi .
\]
令 \(H_F=(I-P)F,\ J_F=(I+P)F\)。直接相加相减得
\[
 \frac{M_++M_-}{2}
 =\sum_{j=1}^{\tau}\frac{H_F(X_{j-1})+H_F(X_j)}2,\qquad
 \frac{M_+-M_-}{2}
 =\frac{J_F(X_\tau)-J_F(X_0)}{2}.
\]
若 \(H_F=H\)，两端符号相同，左侧两量依次为
\(L_n-nR\) 和 \(g(X_\tau)-g(X_0)\)，其中 \(g=F|_+\)。
两项平方和的期望等于 \(\mathbb E_\nu M_+^2\)。
第二项平方期望为 \(2\langle g,(I-C^n)g\rangle_\nu\)，立得 (58)。

## 取极限

改取 \(F_\epsilon=((1+\epsilon)I-P)^{-1}H\)，\(\epsilon>0\)。
遍历性与 \(\pi H=0\) 排除了 \(\sigma_H\) 在 1 的原子，所以 \(H_{F_\epsilon}\to H\) 于 \(L^2(\pi)\)。
步前占用及反转给两端平均和在 \(L^1(\nu)\) 趋于 \(L_n-nR\)。
同时 \((I-P^2)^{1/2}F_\epsilon\) 在 \(L^2(\pi)\) 收敛，极限范数平方为 \(\mathcal E_H\)。
这是谱表示上的支配收敛，支配平方函数正是 \((1+t)/(1-t)\)。
把鞅平方和等式用于任意两个 \(\epsilon\) 的差，得正反鞅都在 \(L^2\) 里收敛。
故有确切余项
\[
 \operatorname{Var}_\nu L_n
   = n(1+R)\mathcal E_H
     -\frac14\lim_{\epsilon\downarrow0}\mathbb E_\nu
        [J_{F_\epsilon}(X_\tau)-J_{F_\epsilon}(X_0)]^2 .
\]
舍去末项即得所需上端。再除以 \(n\)，末项趋零。
具体地，固定 \(\epsilon\) 时端点差的二范数至多 \(2\|J_{F_\epsilon}\|_{L^2(\nu)}\)，
与 \(n\) 无关。端点差除以 \(\sqrt n\) 后的逼近误差由两向鞅平方和一致控制，
先固定 \(\epsilon\) 送 \(n\to\infty\)，再送 \(\epsilon\downarrow0\)。

## 全支撑的反向检验

取 \(\pi\) 为公平符号和 \([0,1]\) 均匀变量的乘积，\(R=1\)。
以相对于 \(\pi\) 的密度 \((1+\beta)x^\beta\)，\(\beta>0\)，作独立 Metropolis 提议。
忽略零测度端点即可。该链可逆遍历，提议有拓扑全支撑。
给定 \(x\) 的接受率为
\[
   a(x)=\int_0^1(1+\beta)\min(x^\beta,y^\beta)\,dy
        =(1+\beta-\beta x)x^\beta .
\]
在关于符号为奇的函数上 \(P\) 恰是乘以 \(1-a(x)\)，因为接受后符号公平。
若有解，其奇部必为 \(H/a(x)\)。当 \(\beta=1/2\) 时
\(\int_0^1 a^{-2}\,dx=\infty\)，但
\(\mathcal E_H=\int_0^1(2/a-1)\,dx<\infty\)。
当 \(\beta=1\) 时连后一积分也发散。
这一区别不影响用具有正密度下界的 Haar 与公平号独立提议给出的有限格保证。
一般可逆算法仍须另证明该符号的代价，不能由 \(Q\) 单独推出。
