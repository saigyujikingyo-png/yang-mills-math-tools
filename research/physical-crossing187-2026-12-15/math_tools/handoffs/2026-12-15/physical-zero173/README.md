# 第 173 轮　固定两份的单份流线与低频反向

2026-12-17，狄拉克独立路。接 [第 172 轮](../physical-trace172/README.md) 和 [原式 (29)](../physical-stride168/INPUT.md)。本轮把真 \(m_A\) 下固定两份的反向问题压到**一份原场上、空间和时间都低的一张有限表**。不需要原扩散端点作用窄、整段路径带内或每轮补抽伙伴。仍未证明这张低频表在原史上一致有界。

## 1　原对象和物理次序

四维各向同性基本 \(SU(2)\) Wilson，正边概率 Haar，单位三球，正向面各一次，实部半迹。四边同长 \(L,\ 8\mid L,\ V=L^4,\ \beta\to\infty,\ \beta=O(\log L)\)，\(S=\sum_p(1-\operatorname{Re}P_p),\ Y=\beta S,\ \rho=e^{-Y}/Z,\ D=\beta^{-1/2}\nabla,\ H=D_\rho^*D\)。沿 [原史](../../2026-12-12/physical-rg83/INPUT.md)、[普通 S1](../physical-spectra116/RECORDS.md) 无界支在空间 \(u(4,8,32)\) 取 \(X=K_j(1)^2/K_j(2)\to\infty,\ X(K_j(1)K_j(3)/K_j(2)^2-1)=O(1)\)，\(La_{\rm lat}=16u,\ u=2^j u_0\)。先定有限物理前缀、几何与精度，在同史充分晚参考外盒内取充分细相容格，再扩外盒，最后增长物理层。指定相、点规、平移、完整 Gauss 热迹、电通量、重数、首根一份及共同四体积减法不变。

真片硬号 \(h=e_A\)，号数 \(M_{\rm lab}=X+O(1)\)，\(p_h(t)=\langle h,(I-e^{-tH})h\rangle\)，\(m=m_A\) 是 \(p_h(m)\ge1/4\) 的首个整数。[DK15](../physical-dirac170/SHELL.md)、[LY24](../physical-layer172/RETURN.md) 给 \(p_h(1)=O(1/X),\ m\gg L^2,\ \log m=o(V)\)。两份独立真场起步，\(T=(K\otimes K)P_{\diamond,C}(K\otimes K)\)，\(K=Q_0Q_1Q_2Q_3Q_2Q_1Q_0\)，固定整色 \(C\) 每对同名边分别保持六钉内积之和。实际读数 \(\Gamma_m\) 保留首末原次序并扣掉换序。\(M=V/256\) 以下指粗胞数，与号数区分。

## 2　可直接转出的判据

给每个号抽一次独立公平实符号，\(b=\sigma_A\)，固定原 \(m\)。在一份 \(U\sim\rho\) 上算
\[
 g=e^{-H}(1+mH)^{-1}b,\qquad W=\sqrt m\,Dg,\qquad
 \dot X_t=\sqrt m\,W(X_t),\quad X_0=U,\quad 0\le t\le1.
\]
用缩放切向量，每个 \(4^4\) 粗胞 \(x\) 读 \(a_x(t)=\sum_{x(i)=x}D_i Y\, W_i(X_t)\)，两个因子同在 \(X_t\) 取值。令 \(u(t)\) 是 \(1+|a(t)|_{\ell^2}\) 的累积分布函数，胞指标二范不除体积。对酉格动量 \(\theta\) 取
\[
 \mathfrak a_{\theta k}=\sqrt2\int_0^1
            \widehat a(\theta,t)\sin(k\pi u(t))\,dt,\qquad
 d_k=\pi k/\sqrt m,\qquad \omega_\theta=4\sum_\mu\sin^2(\theta_\mu/2).
\]
对任意固定 \(0<\epsilon\le1\)，只需 \(\omega_\theta\le\epsilon^2,\ 1\le k\le\epsilon\sqrt m\)。在此范围内令
\[
 \mathcal S_\epsilon=\sum_\theta
    \left(\sum_k\frac{d_k|\mathfrak a_{\theta k}|}{\omega_\theta+d_k^2}\right)^2,
 \qquad
 \mathcal J_\epsilon=\sum_\theta
    \left(\sum_k\frac{\sqrt{\omega_\theta}|\mathfrak a_{\theta k}|}{\omega_\theta+d_k^2}\right)^2 .
\]
[ZR87](LOW.md) 在同一原 \(m_A\) 有
\[
 \boxed{\quad
 1-\Gamma_{m_A}\ge
      \frac{c\,e^{-C(\epsilon^{-2}+E\mathcal S_\epsilon)}}
           {1+\epsilon^{-2}+E\mathcal J_\epsilon}-Ce^{-cV}.
 \quad}
\]
期望只对独立实符号和单份真律取。特别 \(E(\mathcal S_\epsilon+\mathcal J_\epsilon)=O(1)\) 对某一固定 \(\epsilon>0\) 即够。若该平均受极少数轨道影响，[ZR74、76](FREQUENCY.md) 和 [ZR88–89](LOW.md) 改用有信号流线的分位数。若真实损失趋零，则在有界密度改权的单份真律上，**每个**固定 \(\epsilon\) 的低频两项之和都必须依概率趋向无穷。零格动量只读有向原函数的频率系数，权 \(\sqrt m/(\pi k)\)。这里没有把流线频率解释为物理轴能量或 \(H\) 的本征值。

## 3　各段证明和限制

| 证明 | 可以单独复用的步骤 |
|---|---|
| [ZR1–16](CURRENT.md) | \(q=\sqrt m\delta W\) 逐场有界。沿流线用雅可比和紧支撑时间权分部，允许先看整段再决定标记。单用 [TT61](../physical-trace172/LAYER.md) 即得不测原扩散端点、允许窄峰的总作用积分版，空间上仍多一项。 |
| [ZR17–28](RESERVE.md) | 在同一份伙伴的时间边上构造可交换的多参数换元。每胞先走各自时长，再统一补齐真实总增量。随场时长的雅可比含两个总活跃量之比。储备非均匀项依条件中心化来支付。 |
| [ZR29–41](WEIGHT.md) 与 [ZR42–52](MARK.md) | 以原作用的短时差分作为有界速度的散度。证明加权距离矩，并直接估计 \(a(P_s^{(1)}(\eta W))-P_s(\eta a(W))\) 的空间费用。允许每个输出行有自己的储备乘子。未把各项拆开付 \(L^2\)。 |
| [ZR53–69](LIFT.md) | 沿线选逐胞暂存量 \(p(t)\) 与邻胞流 \(J_t\)，使 \(a=\dot p/\sqrt m+\nabla_{\rm lat}^*J_t\)。零和部分先入伙伴，在第一份施一次短热流，再补标量总量。所有字回到原固定色的逐根或逐对亏投影。 |
| [ZR70–84](FREQUENCY.md) | 沿每条流线另解一维正算子。ZR72 对固定两份给出无额外条件的最优时间试验下端。ZR77 是二次费用的精确解；ZR83 证明二次费用不能直接支付指数权。 |
| [ZR85–96](LOW.md) | 重新计时使输入胞向量的模有逐线上端。用周期二的有限三角核截去高时间频率，余下低频与格动量共同取逆。重计时带回的邻胞流平方按原 \(dt\) 收费。 |

[ZR82](FREQUENCY.md) 的单频列在旧空间与时间静态费用发散时仍通过新检验。[ZR83](FREQUENCY.md) 的峰例保留二次费用有界却使指数积分发散。两者均只检查逻辑与系数。没有得到单份低频表的 Wilson 一致上端，未排除 [极慢支](../physical-quarter169/SLOW.md)，未给 \(X_jJ_j=O(1)\)、\(b_j\to0\)、单尺度 32 或物理质量隙。

## 4　物理对照

沿 [第 170 轮审计](../physical-dirac170/AUDIT.md)、[磁亲和](../physical-cross118/README.md) 与 [自由模复核](../physical-noether168/CHECKS.md) 的同一对照。

* 对 \(S^1\) 的两切面，唯一混合奇异值是面半迹绝对值，可为零。ZR26–28、66 的同一份内字依赖 \(S^3\) 给两个单位奇异值及 DK6 的播种，不直接适用于紧致 \(U(1)\)。单色与三独立色 Maxwell 的磁亲和上端为 \((4v_1v_3/(v_1+v_3)^2)^a\)，\(v_i=\coth(\pi i/32)\)，\(a=1,3\) 分别约 \(0.7594,0.4379\)。横模 \(a_{\rm lat}E=2\operatorname{arsinh}\sin(\pi/N_x)\)，方盒 \(x=Y_{\rm phys}\) 加细给 \(Y_{\rm phys}E\to2\pi\)，固定纵轴 \(Y_{\rm phys}\) 再令 \(x\to\infty\) 则为零。ZR4 的辅助流及 ZR77 的正二次解对自由有限模也可构造，本身不鉴别真实正隙。
* 两味伴随 Dirac 的形式两圈多项式 \(2-40z\) 在 \(1/20\) 消失。费米子或热边界超对称物质会改写单胞条件律、漂移和 ZR48 的单面作用式。没有据此判定 Banks–Zaks 或其他共形窗口。\(1+3e^{-t/2}\) 有界且严格对数凸仍不能代替横向发散极限。
* 三维 Ising 热临界对照取 \(Z_c\) 固定，\(Z_c/u_j\to0\)，固定 \(N_\tau\) 加细则 \(N_\tau a_{\rm lat}\to0\)。本轮仍取同比四圆，ZR87 不提供跨热临界的统一控制。
* 实正弦、余弦双模在同一格点的平方和为常量，中心化同边迹对最低模和紫外模都可为零。辅助根 \(8\sin^2(k/2)\) 在 \(k=\pi/2\) 为四。ZR86 的流线低频与这种紫外扣均值也需分开。

## 5　复算

从项目根执行

~~~sh
cd math_tools/handoffs/2026-12-15/physical-zero173
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[check.py](check.py) 和 [band.py](band.py) 用本机 NumPy 离线核 769 条圆流、20 个非线性换元、标量与矩阵热流换位、12 个双份抬升、9,216 个时间与四维空间约束、159 档时间谐波及非均匀时钟。数值上端见复算输出，保留负向对照。[Audit.lean](Audit.lean) 读已有缓存，仅核 26 条有限标量式。解析估计、物理前提和历史限序由正文及原引承担。无生产样本，不写缓存或冻结件。
