# 四词、短弧和方向相反的两份余量

[主控固定稿](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/91cfbddfe82773e841d9646e6a78745022d98023/research/thermal-return-2026-12-03/math_tools/handoffs/2026-12-03/thermal-return/README.md)的 GRAM (4)、CHORD (10) 和 AFFINITY (18) 三式在所列前提下成立。以下逐项复核有限格步骤。原构造的局域场矩、极限存在和支撑相假设沿用原文，未在这里重新证明。

## 1　实际的四个位置

写 \(t=2m,\ h=N/2-2r>0\)， \(A_x=U_x A U_x^*\)，
\(R_c=Z_N^{-1/2}E_x A_x\Pi_c T^h A_x^*\)。在 T 与粗平移共同谱基，\(B=A_y^*A_x\)。迹循环后，[GRAM (4)](../thermal-return/GRAM.md) 左侧为
\[
 E_{x,y}\sum_{i,l}Z_N^{-1}(\lambda_i\lambda_l)^h
 |B_{il}|^2\,1_{\chi_i=\chi_l}.
\]
用独立窗口平均的字符模平方放大指标，写 \(u=x-y,\ z=w-w'\)，四个点来自四次独立选址。全体平移 \(-y\) 后得到
\[
 Z_N^{-1}{\rm Tr}\left[T^h A_{z+u}^{*} A_z T^h A_0^{*}A_u\right].
\]
两个带内相邻核也有各自的空缓冲。总宽 \(2h+4r=N\)。若谱指标次序反过来，则把 z 换为 −z 后取同一平均。复相位、非正规 A 下逐项仍成立，单个 z 上的迹可以带符号或虚部。

对每一轴，u、z、u+z 的极大点质量至多 \(1/M\)，最后一项由独立卷积。三个轴独立，取 \(R=\max_\alpha\min(|u_\alpha|,|z_\alpha|,|u_\alpha+z_\alpha|)\)，有
\(\Pr(R\le j)\le [3(2j+1)/M]^3\)。在原[多簇切口](../../../../scalar/thermal_multicluster_rank.md)与固定分离矩条件下，孤立词八阶差保证四次衰减。分层和中应用
\((j+1)^{-4}-(j+2)^{-4}\le4(j+1)^{-5}\) 后，常数至多 \(864\sum_{l\ge1}l^{-2}<1728\)。所以 \(\mathcal K=\sum_c\|R_c\|_2^2=O(Q^{-3})\)。若绑死 \(z=-u\)，角点之一总在 0，小球计数立即失效。

## 2　短圆时长与弦不等式

令 \(p_i=\lambda_i^N/Z_N,\ q_i=\lambda_i^t/Z_t,\ v_i=p_i/q_i\)，只在正谱上计费。令 \(\omega=E_j-E_i\)，\(\nu_{ij}=\lambda_i^{N-2r}|A_{ji}|^2/Z_N\)。
设 \(a_i=\sum_j\nu_{ij}/p_i\)，\(l_i=\sum_j\nu_{ij}e^{-am\omega}/\sqrt{v_i}\)。行内 Cauchy 给
\[
 (\sum_j\nu_{ij}e^{-am\omega/2})^4\le
 p_i a_i^2\cdot(p_iv_i)\cdot l_i^2 .
\]
这解释了中央新增长度为 \(m/2=t/4\)。实际插入若用整数格，需 \(4\mid t\)，否则这一点只作谱插值。全谱权窗的证明用指数权无此要求。

在字符内用 4,4,2，在字符间用 4,2,4。由对角平方受平方对角控制、\(\sum_{i\in c}l_i=\langle T^m/\sqrt{Z_t},R_c\rangle\)、以及
\(\sum_{i\in c}p_i v_i=Z_t Z_{2N-t,c}/Z_N^2\)，得到 [CHORD (10)](../thermal-return/CHORD.md)。若先限制外端，整条弦须同步限制。反向、零跃迁均已在正矩阵权中。被删外端的例外费只在固定分离处估计。

## 3　用正负两部分改进 (18)

取字符集合 \(\mathcal A\)，令 \(w=p(\mathcal A^c)\)，
\(K_{\mathcal A}=\|\sum_{c\in\mathcal A} R_c\|_{\rm HS}^2\le|\mathcal A|\mathcal K\)。
记 \({\cal F}=Z_N^{-1}{\rm Tr}[T^{N-4r}(A^*A)^2]\)。给定 \(\epsilon\le\omega\le E\) 的正窗，\(b=(N-t)/2,\ d=1-e^{-ab\epsilon}\)。任意实数 c 取
\[
 \phi_i=1-c\sqrt{q_i/p_i},\quad
 D_+(c)=\sum_{i\in\mathcal A}p_i(\phi_i)_+^2,\qquad
 D_-(c)=\sum_jp_j(-\phi_j)_+^2 ,
\]
其中 \(i\in\mathcal A\) 表示字符入选。则
\[
 \boxed{\nu[\epsilon,E]\le
 \sqrt{{\cal F}(w+D_+(c)/d^2)}
       + e^{atE/2}\sqrt{K_{\mathcal A}D_-(c)}/d.}                  \tag{A}
\]
因为 \(\phi_i-e^{-ab\omega}\phi_j=1-e^{-ab\omega}\)，在窗中 d 由 \((\phi_i)_++e^{-ab\omega}(-\phi_j)_+\) 上控。第一项连同未保留外端一起作 Cauchy，两个外端集合互斥。第二项用
\[
 \nu_{ij}e^{-ab\omega}
   =\sqrt{p_j}\, e^{at\omega/2} Z_N^{-1/2}
       \lambda_i^{N/2-2r}|A_{ji}|^2 .
\]
指数置换成窗上端后，同字符的 i 和为 \(R_c\) 的 jj 元。矩阵对角平方和受整个矩阵平方范数控制，得到 (A)。\(D_-(c)\) 要包含所有 j，不能只留原外端。这里没有把端片上逐点的有符号密度差认作谱上的正负部。

取 \(c=H=\sum\sqrt{p_iq_i}\)，两份平方和至多 \(D=1-H^2\)。对第二次 Cauchy 配对可得只读三圆的新行
\[
 \boxed{\nu[\epsilon,E]\le \sqrt{{\cal F}w}
  +\frac{\sqrt{D({\cal F}+e^{atE}K_{\mathcal A})}}d .}              \tag{B}
\]
也可用 \(|\mathcal A|\mathcal K\) 放宽。它比[原式 (18)](../thermal-return/AFFINITY.md)少一个非负交叉项。两项原成本相同时根号部分缩小为原来的 \(1/\sqrt2\)。未改幂次。若有可信分边信息，(A) 允许只要求 \(D_+\to0\)，把更昂贵的相空间系数仅乘在 \(D_-\) 上。

[复算](characters.py)另用含非实相位的 56 个正循环张量核、各自的非正规词，直接比对 2598 个位置、168 个限制弦与 504 个正窗。亦重放令 z=u 的有偏版本。这些是浮点与有限模型检查。证明使用上面的恒等式与不等式。上游 48 个有理模型另外核对，没有用有限组数替代无界序列。
