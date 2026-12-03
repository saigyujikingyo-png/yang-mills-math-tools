# 第二十五轮独立复核　自由标量的真实半片预测和有限时间修正

取四维无限体积中心自由实标量，质量 \(m\ge0\)，空间坐标 \((x,y,z)\)，\(p=(p_x,p_\perp)\)。固定整数 \(k\ge0\)，可取 8。令
\[
 E=\sqrt{m^2+|p|^2},\quad M=\sqrt{m^2+|p_\perp|^2},\quad
 u=\operatorname{arsinh}(p_x/M),\qquad
 v_T=(i p_z)^k e^{-TE/2+i\delta\sqrt T\,u}.
\]
忽略 \(M=0\) 零测集。\(p_T\) 为 \(v_T\) 在时零旧半片 \(x\le L=s\sqrt T\) 上的预测平方占它在整片上平方的比例。下文先在自由模型内给真实线性试词，再精确识别任意有限 T 的投影。与[上轮单侧下端](../quarter-plane/GAP.md)使用同一个齐次平方。

**结论。** \(m>0\) 时，令 \(\epsilon=(mT)^{-1/2},\,d=\delta/\sqrt m,\,l=s\sqrt m,\,Y=2(l-d),\,n=2k+2\)，以 \(\Phi,\varphi\) 表示标准正态分布函数和密度。则
\[
 \boxed{\displaystyle
 p_T=\Phi(Y)+\varphi(Y)\left[\epsilon+\epsilon^2
 \left(\frac{(2n+1)Y-Y^3}{8}
             +d\left(n+\frac43-\frac{Y^2}3\right)\right)\right]
       +O_{k,d}(\epsilon^3).}                                      \tag{1}
\]
误差对所有实 s 一致，对紧集中的 d 一致。首项为 \(\Phi(2(sm-\delta)/\sqrt m)\)。质量为零时固定 s 的答案由 \(\delta\) 的符号决定，见第 5 节。这里的等号依赖时零高斯场，未推出 Wilson 原场的预测下端。

## 1　时零范数和可直接使用的下界

空间 Fourier 变换 \(\mathcal F_+\) 用 \(e^{ip\cdot x}\) 的酉归一化，快度 Fourier 变换用 \(e^{-i\omega u}\)。整片线性场的等距表示为
\[
 \mathcal H=L^2(d^3p/(2E)),\qquad \phi_0(h)\longleftrightarrow
 \mathcal F_+ h,\qquad
 \partial_z^k\phi_0(h)\longleftrightarrow (ip_z)^k\mathcal F_+h .
\]
把共同归一化吸入源。正时距 \(T/2\) 的场与时零场的协方差多出 \(e^{-TE/2}\)，故给定整片的预测正是 \(v_T\)。先用光滑源再取预测的 \(\mathcal H\) 极限即可，未要求裸点场有有限方差。相位满足 \(v_T(-p)=\overline{v_T(p)}\)。若须用有限实空间平移实现调制，对每个固定 T 在有限测度 \(|p_z|^{2k}e^{-TE}d^3p/(2E)\) 下逼近相位。全部 \(e^{ia\cdot p}\) 的包稠密，由有限测度 Fourier 唯一性即得。以 \(f(p)\mapsto\overline{f(-p)}\) 对称化可取实系数。

设 \(\mathcal A_L\) 为旧片光滑紧支撑线性读数的闭包。高斯正交余项与旧片任意有限组读数联合高斯且协方差为零，故与整个旧片独立。于是即使允许所有非线性预测也有
\[
 p_T\|v_T\|^2=\sup_{g\in\mathcal A_L}
       (2\operatorname{Re}\langle g,v_T\rangle-\|g\|^2).
                                                               \tag{2}
\]
以下把实空间变量记为 \(X=\sqrt{m/T}\,(x,y,z)\)，\(q=\sqrt{T/m}\,p\)，\(R=|q|,\ b=\sqrt{1+\epsilon^2R^2},\ a=\sqrt{1+\epsilon^2|q_\perp|^2}\)。剥去平方共同因子 \(e^{-mT}(m/T)^{k+3/2}/(2m)\)，得到权 \(w_\epsilon=1/b\) 和源
\[
 H_\epsilon(q)=(iq_z)^k
  \exp\left(-\frac{R^2}{2(1+b)}
     +i d\,\frac{\operatorname{arsinh}(\epsilon q_x/a)}{\epsilon}\right),
 \quad H_0=(iq_z)^k e^{-R^2/4+i d q_x}.
\]
在普通 \(L^2(d^3q)\) 中 \(H_\epsilon\to H_0\)，因为 \(\epsilon\le1\) 时有多项式乘指数衰减的共同支配。令
\[
 h_0=\mathcal F_+^{-1}H_0
    =2^{3/2}(-\partial_{X_z})^k e^{-|X-d e_x|^2},\qquad
 h=\mathbf1_{X_x<l}h_0 .
\]
真实试词为 \(\phi_0(e^{-mT/2}(m/T)^{(3+k)/2}h(X))\)。固定 T 时 \(1/(2E)\le1/(2m)\)，故不连续截断在时零合法。先以旧开半片内的光滑紧支撑核逼近 h，误差在缩放的预测范数至多是普通 \(L^2\) 误差。若只读导数场，取分离变量的光滑截断逼近原高斯，再对 z 分部积分。x 的边界不产生导数，横向尾部连同前 k 阶导数同时趋零。

由 \(0<w_\epsilon\le1\) 和支配收敛，(2) 中这一试词给出的比例趋于
\[
 \frac{2\operatorname{Re}\langle h,h_0\rangle-\|h\|^2}{\|h_0\|^2}
  =\frac{\int_{-\infty}^l e^{-2(X_x-d)^2}dX_x}
          {\int_\mathbb R e^{-2(X_x-d)^2}dX_x}=\Phi(Y).
\]
对任意精度，可先固定一个缩放后的有限支撑光滑试词，再取所有充分大的 T。正相位将中心移向正 x，物理位置为 \(\delta\sqrt T/m\)。

## 2　有限 T 时自由半片恰好给出快度投影

平移旧片至零，目标乘 \(e^{-iLp_x}\)。逐横向动量用 \(dp_x/E=du\)，记快度变换为帽号。旧片恰等于闭子空间
\[
 \mathcal K=\{f:\ \widehat f(-\omega,p_\perp)
                   =e^{\pi\omega}\widehat f(\omega,p_\perp)\}.
\]
故将 \(e^{-iLp_x}v_T\) 变换后，逐对 \(\omega,-\omega\) 的正交投影为
\[
 (P F)(\omega)=\frac{F(\omega)+e^{\pi\omega}F(-\omega)}{1+e^{2\pi\omega}},
 \qquad p_T=\|P F\|^2/\|F\|^2.                                    \tag{3}
\]
这里没有对 \(-\omega\) 项作复共轭，横向动量保持不动。

**两侧包含的直接证明。** 对 \(g=\mathcal F_+ h,\ h\in C_c^\infty(x<0)\)，快度移至 \(u-i\pi\) 时 \(p_x\) 变号，故 \(g(u-i\pi)=g(-u)\)。在下条带 \(\operatorname{Im}p_x\le0\)，负 x 支撑使指数模不超过 1。沿 x 分部积分任意多次可使竖边消失，移线得 \(\widehat g(-\omega)=e^{\pi\omega}\widehat g(\omega)\)。反向用 \(h\in C_c^\infty(x>0)\) 和 \(g=2E\mathcal F_+h\)，上移 \(i\pi\) 时 E 多一个负号，给 \(\widehat g(-\omega)=-e^{-\pi\omega}\widehat g(\omega)\)，正好垂直于 \(\mathcal K\)。所以每个 \(f\in\mathcal K\) 满足 \(\int \overline{\mathcal F_+ h}\, f\,d^3p=0\) 对所有正侧测试成立。其逆变换作为温和分布支在 \(x\le0\)。快度移线的相关背景可参看[原文第 18–19 页](https://arxiv.org/pdf/1601.07092#page=18)，这里的时零闭包和两侧包含由上述测试与下段逼近直接给出。

**闭包和只读横向导数。** 对任何这种分布，先在横向动量用紧支撑光滑截断避开 \(p_z=0\)，再在 x 以支在 \((-2h,-h)\) 的单位积分光滑核卷积。两操作保持负侧支撑，先后撤销时按有界乘子支配收敛回到 \(\mathcal H\) 原向量。固定两截断后，所得波属于无权 \(L^2\)，因为纵向卷积乘子迅速衰减，横向有界。除以 \((ip_z)^k\) 后，在 \((x,p_\perp)\) 变量用仍在负侧、横动量仍避开零面的光滑紧支撑函数作 \(L^2\) 逼近。在这块横动量区，乘回 \((ip_z)^k\) 后的加权误差由该 \(L^2\) 误差控制。逆横向变换所得核是 Schwartz 函数且 x 支撑紧含负侧，横向再作光滑截断即得三维紧支撑。最后一步按 Schwartz 拓扑收敛，\(m=0\) 时 \(1/|p|\) 在三维局部可积也足够。由此 \(\mathcal A_0=\mathcal K\)，只读任一固定阶横向导数也有同一闭包。逼近实波时可始终取实部。光滑核还可先卷积小光滑核，再作有限平移和，留出正的旧侧缓冲，全程不需时零点值。

## 3　把时零权的精确投影变成半线积分

回到 \(m>0\) 的缩放坐标，取正实部平方根定义
\[
 \gamma_\epsilon(q)=(a+i\epsilon q_x)^{-1/2},\qquad
 |\gamma_\epsilon|^2=w_\epsilon .
\]
乘 \(\gamma_\epsilon\) 是从加权空间到无权空间的酉映射，且将旧片恰映到普通 \(L^2\) 旧片。事实上
\[
 \gamma_\epsilon=\frac1{\sqrt\pi}\int_0^\infty
      t^{-1/2}e^{-at}e^{-i\epsilon t q_x}\,dt .
\]
在本空间约定下只向负 x 平移，故保持旧片。反向对旧开片内紧支撑光滑核，用 \(\gamma_\epsilon^{-1}=(a+i\epsilon q_x)\gamma_\epsilon\)，其逆变换仍在旧片且属 \(L^2\)。这里 a 只动横向，纵向求导不增加支撑。再用旧片光滑核的稠密性即可。因此
\[
 p_T=\frac{\|\mathbf1_{X_x<l}\mathcal F_+^{-1}(\gamma_\epsilon H_\epsilon)\|_2^2}
           {\|\gamma_\epsilon H_\epsilon\|_2^2}.                    \tag{4}
\]
这也给出任意有限 T 上达到上确界的逼近法。先截取分子的实空间波，在旧片内光滑紧支撑逼近，再乘逆因子，按第 2 节返回真实试词。不能简单把未经因子处理的源截断后当成有限 T 最优解。

## 4　二阶系数

写 \(Q=|q_\perp|^2\)。在无权 \(L^2\) 中有
\[
 \gamma_\epsilon H_\epsilon=e^{-i\epsilon q_x/2}H_0
    \left[1+\epsilon^2 B(q)\right]+O_{k,d}(\epsilon^3),\qquad
 B=\frac{R^4}{16}-\frac{R^2}4-i d q_x\left(\frac Q2+\frac{q_x^2}6\right).
\]
可对 \(\epsilon\) 逐次求导至三阶。用
\(\operatorname{arsinh}(\epsilon q_x/a)/\epsilon
 =\int_0^{q_x}(1+\epsilon^2(Q+t^2))^{-1/2}dt\)
去掉表面奇点，三阶导数由多项式乘 \(e^{-cR}\) 控制。由 Cauchy，截到任意半片后平方积分的误差仍统一为 \(O(\epsilon^3)\)。一阶负相位把中心向左移 \(\epsilon/2\)，故首项是 \(\Phi(Y+\epsilon)\)。

横向用 Plancherel，按 \(|q_z|^{2k}e^{-Q/2}\) 的归一权有 \(E Q=n,\ E Q^2=n(n+2)\)。对纵向逆变换，以 \(v=X_x-d+\epsilon/2\) 为中心变量，将 \(iq_x\) 换成 \(-\partial_v\)。横向积分后的二阶交叉项等于密度乘 \(2b_2(v)\)，其中
\[
 b_2(v)=v^4-(n/2+2)v^2+(n^2+2n+4)/16+
               d(4v^3/3-(n+2)v).
\]
按 \(V\sim N(0,1/4)\) 有 \(E b_2(V)=(n^2-1)/16\)。分母归一化减去这一均值。设
\(C(y)=((2n+5)y-y^3)/8+d(n+4/3-y^2/3)\)，则
\[
 C'(y)-y C(y)=2(b_2(y/2)-E b_2(V)).
\]
所以 (4) 等于 \(\Phi(Y+\epsilon)+\epsilon^2\varphi(Y)C(Y)+O(\epsilon^3)\)，再展开第一项即为 (1)。例如 \(\delta=s=0\) 时平方份额是 \(1/2+1/\sqrt{2\pi mT}+O_k((mT)^{-3/2})\)。该正号能同时排查空间平移和因子支撑的反号。

## 5　质量为零的反向对照

若 \(m=0\)，先令 \(p'=Tp\)，除归一化外波包不变，墙移相位 \(e^{-is p'_x/\sqrt T}\) 在该波的 \(L^2\) 范数中趋于恒等。快度调制令频谱向 \(+\delta\sqrt T\) 平移。由 (3)，固定 s 时 \(\delta>0\) 有 \(p_T\to0\)，\(\delta<0\) 有 \(p_T\to1\)。例如先把未调制频谱截在紧区间，平移后与反射区间不交，交叉项消失，再撤截断即可。

当 \(\delta=0\)，未移墙的波在快度上偶。由 (3) 极限是 \((1+E\operatorname{sech}(\pi\omega))/2\)，其中频率按该波模方归一。平移快度 t 后与自身配对，按横向半径 \(r^{2k+1}dr\) 积分，利用 \(\cosh(u+t)+\cosh u=2\cosh(t/2)\cosh(u+t/2)\) 得
\(E e^{it\omega}=\operatorname{sech}^{2k+2}(t/2)\)。用
\(\int e^{it\omega}\operatorname{sech}(\pi\omega)d\omega=\operatorname{sech}(t/2)\)
（代 \(v=e^{2\pi\omega}\) 作 Beta 积分），可得
\[
 \lim p_T=\frac12+\frac1{4\pi}\int_{\mathbb R}
                      \operatorname{sech}^{2k+3}(t/2)\,dt
         =\frac12+\frac{\binom{2k+2}{k+1}}{2\cdot4^{k+1}} .
\]
\(k=0,8\) 分别为 \(3/4,77691/131072\)。这个无隙例说明去掉调制会改变判别门槛。

## 6　复算和结论边界

在项目根运行

    python3 -B math_tools/handoffs/2026-12-03/corner-team/seed25-proof.py

[复算程序](seed25-proof.py) 只读、只需标准库。逐有理数检查第 4 节多项式恒等式及两个无质量值。另以两个独立的数值积分比较 (3)、(4)。在 (4) 中对半线 Fourier 核配对，写 \(\gamma H=A(q)e^{i\theta(q)}\) 并剥去横向共同相位。对每个横动量，半线平方等于全线一半再加
\[
 \frac1{2\pi}\iint A(q)A(r)
 \frac{\sin(l(q-r)-\theta(q)+\theta(r))}{q-r}\,dq\,dr .
\]
对角差商为 \(l-\theta'(q)\)。\(\epsilon=.32\) 时 \((d,l,k)=(0,0,0),(.65,.2,2),(-.25,.1,8)\) 的两法结果分别约为 .613272156829、.354605060589、.802887587692。另以两组求积尺度复核 12 个渐近点。数值部分只作反号和系数检查，不是区间证明。上述自由场为无限体积单时零片。若原问题还含对跖片，线性试词只用近片仍给同一下界，需另有相同的极限上界才能判定两片份额。没有对有限周期、任意相互作用模型或各质量分量不可单独读取的混合场假设同一等号。
