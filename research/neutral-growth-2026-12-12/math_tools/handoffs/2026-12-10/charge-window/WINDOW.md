# 同一总荷投影的指数小尾项

## 命题

普通有限空间格的 SU(2) Wilson 转移，所有物理 Gauss 态和中心扇区均保留。时间耦合 $\beta>0$，空间面权保持原样。令 $s=9/8$，指定 $b$ 条不同空间边，以 $n=2j$ 标记每条边在动能表示中的电荷。固定使用[第 50 轮的投影](../least-response/KINETIC.md)
\[
 L_n(x)=\sqrt{x^2+(n+1)^2}-\sqrt{x^2+1},\qquad
 P=\mathbf1_{\{\sum_{e=1}^b L_{n_e}(s\beta)\le3b/2+7\}},\qquad Q=I-P .
\]
记 $V=K^{1/2}P_G M$，$K$ 为各原边时间卷积，以平凡表示归一，$P_G$ 为 Gauss 平均，$M$ 为完整磁作用半权。写 $A=V^*V,G=VV^*$，$\lambda=\|A\|=\|G\|$，$A_P=V^*PV$。令 $z(x)=2e^{-x}I_1(x)/x$。有
\[
 0\le A-A_P,\qquad
 \Delta:=\frac{\|A-A_P\|}{\lambda}
 =\frac{\|QGQ\|}{\lambda}
 \le s^{-7}\left[\frac{z(\beta)}{s^{3/2}z(s\beta)}\right]^b
 \le s^{-7}\left(1+\frac1{36(\beta+1)}\right)^{-b}.              \tag{1}
\]
更强的是对所有 $\beta>0$ 和 $b\ge192$，
\[
 \boxed{\Delta\le e^{-b/1200}.}                                    \tag{2}
\]
这是一格原作用的确定性估计。总荷窗包含的状态数随盒子迅速增长。单边固定上限与这里的总和约束具有不同的真空占有性质。

## 1. 逐边保留归一化

对任意所选子集 $S$，只将这些边的动能参数换为 $s\beta$。动能本征值为 $c_n(x)=I_{n+1}(x)/I_1(x)$。定义
\[
 Y_n=\log_s[c_n(s\beta)/c_n(\beta)]
 \ge\frac1{\log s}\int_{\beta}^{s\beta}L_n(x)\frac{dx}{x}\ge L_n(s\beta).
\]
第一步由 [Riccati 比较](../least-response/KINETIC.md)得到。若荷事件 $E$ 强制 $\sum_{e\in S}Y_{n_e}\ge u$，则按动能的对角正性、Gauss 投影和磁半权夹乘，
\[
 V^*\mathbf1_E V\ \le\ s^{-u} M P_G K_S M,\qquad
 \|V^*\mathbf1_E V\|\le s^{-u}[z(\beta)/z(s\beta)]^{|S|}\lambda.   \tag{3}
\]
第二步只对非负积分核逐点比较后取范数。没有把逐点核序当成算子二次型序。第一种上端也可由 [Chat ETD36 的 R1](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/4dc48c48f0556432196d27803807d191a3f3b745/research/convergence-airy-gccr-20261206/ETD36-KINETIC-TILT-SPATIAL-CUT.md)保留 $C_\beta$ 并改倾斜参数得到。

写 $u=\beta(1-\operatorname{Re}g)$。在 $e^{-u}\sqrt{u(2-u/\beta)}$ 的归一概率上，换元并丢掉 $z(s\beta)$ 在 $u>2\beta$ 的正贡献。对 $0\le u<2\beta$，
\[
 \sqrt{\frac{2-u/(s\beta)}{2-u/\beta}}
 \ge 1+\frac{(1-1/s)u}{4\beta}.
\]
这是把平方根之差有理化后用分母至多 4。又 $E u=\beta+1-\beta I_1'(\beta)/I_1(\beta)\ge \beta+1-\sqrt{\beta^2+1}\ge\beta/(\beta+1)$。得到 (1)。当 $\beta\le32$ 时 $\log(1+1/[36(\beta+1)])\ge1/1189$，已足够证明 (2)。

## 2. 大耦合参数下分开处理极高荷

以下 $\beta\ge32$。令低组为 $0<n<6\beta$，高组为 $n\ge6\beta$。这是分析事件的划分，未更改 $P$。若 $n$ 在低组，
\[
 -\frac{d\log L_n(x)}{d\log x}
 =\frac{x^2}{\sqrt{x^2+(n+1)^2}\sqrt{x^2+1}}\ \ge\frac17
 \quad(\beta\le x\le s\beta).
\]
积分给 $Y_n\ge(1+\log(s)/14)L_n(s\beta)$。低组之和若至少为 $b$，且落在 $Q$ 中，则 (3) 用全部边给相对范数至多 $s^{-7}e^{-b/1134}$，使用了 $\log(9/8)\ge1/9$。

否则，高组的 $L_n$ 之和超过 $b/2$。每个高标签满足
\[
 L_n(s\beta)\ge n(n+2)/(2s\beta+n+2)\ge(48/11)\beta>136.
\]
取 $p=\lceil b/272\rceil$。若高组不少于 $p$ 条，任意选择 $p$ 条已超过 $b/2$。若不足就补足到 $p$ 条。因而必有一个大小为 $p$ 的子集之和超过 $b/2$。逐事件用 (3)，然后用正算子并集界，相对范数至多
\[
 {b\choose p}s^{3p/2-b/2}\le e^{-b/100}.
\]
确实 $b\ge192$ 时 $p/b\le1/136$，$x\log(e/x)$ 在所需区间递增，$\log136<5$，$6/136-(1/2-3/272)/9<-1/100$。在荷表象两种情形均是可测标签事件，合并后再乘 $V$，无需任何链接独立性。由 $s^{-7}<1/2$ 和 $e^{-192(1/100-1/1200)}<1/2$ 得 (2)。

## 3. 归一传播及真空

写 $T=A/\lambda$，$B=A_P/\lambda$，$\widehat T=A_P/\|A_P\|$。$T-B$ 与 $\widehat T-B$ 都介于 $0$ 与 $\Delta I$ 之间，因此
\[
 \|T-\widehat T\|\le\Delta,\qquad
 \|T^N-\widehat T^N\|\le N\Delta .                                 \tag{4}
\]
比较前后使用同一原配置 Hilbert 空间。$PGP$ 的正本征值与 $A_P$ 完全相同，但直接把 $PGP$ 的本征向量视作原配置波函数会丢失端点。映回时用 $V^*P$ 并除以对应正本征值的平方根。在 $b=3L^3$，$L$ 至少按 $a^{-1}$ 增长，$N\asymp h/a$ 时，(4) 比任何 $a$ 的固定正幂更快趋零。截断面只覆盖部分空间边时，剩余空间仍可能无限维。

若 $\widehat T$ 单真空，次谱值 $\hat r$，则真空投影差的范数至多 $\Delta/(1-\hat r)$。因为 $(I-\widehat T)\Omega=(T-\widehat T)\Omega$，在压缩真空正交补上取逆即可。这个结论需要已付的分离量；(4) 自身无此要求。固定物理时段上的指数衰减仍需[独立空间不等式](SPATIAL.md)。

## 4. 有理实值

[复算](check.py)用 $I_1$ 与指数的正级数及几何余项核验下表。列出 (1) 对 $\Delta$ 的严格上端，最后一列只乘 $10^6$，不主张这是生产格的物理时间。

| $\beta$ | $L$ | 一步 | 百万步 |
|---|---:|---:|---:|
| 2.299188 | 4 | $8.14\,10^{-4}$ | 平凡上端 1 |
| 2.299188 | 6 | $2.65\,10^{-10}$ | $2.65\,10^{-4}$ |
| 2.510363 | 4 | $1.75\,10^{-3}$ | 平凡上端 1 |
| 2.510363 | 6 | $3.50\,10^{-9}$ | $3.50\,10^{-3}$ |

两个四格盒的百万步比较仍可用上轮返回方法。一般抽象星形反例中 $\delta$ 可以保持固定；原作用在这一投影下给出更强的体积依赖，故不受该最坏深度限制。
