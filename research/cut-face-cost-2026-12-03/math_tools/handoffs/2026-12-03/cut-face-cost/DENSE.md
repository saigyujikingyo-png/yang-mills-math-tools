# 一层内任意多张电面的小幅减弱

这是对[主控固定张数的空切口稳定性](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/8a0a208b19ef48754008542d0ce62c2811d1e1e5/research/propagated-inner-arms-2026-12-03/scalar/shear_cut_stability.md)的条件推论。比固定张数多允许密集支撑。代价按每张面的相对耦合计算。此页不允许删到零，零耦合另用主控的原结论。

**并行工作的范围。** 归档时对照了主控的[总减弱量版本](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/9ba25fd6d52ab49c3ec1ae9c3f3448c3d1ce0eec/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/collective-cut/BUDGET.md)。由于 \(1-b_e/\beta=t_e/(1+t_e)\le t_e\)，该版本的假设更宽，允许有限张完全删零。本页单独给正耦合的一致可积性证明，没有复核该版本对稀有零事件的估计。

## 1　陈述与输入

在同一固定物理周期、同一正时间光滑分离词 F、同一空键心反射面。按原校准取 \(C_a=E[\theta FF]\) 和改动作用重新归一化的 \(C'_a\)。选任意预定的电面系数
\[
 b_e=\beta/(1+t_e),\quad t_e\ge0,\qquad \sum_e t_e\le B<\infty .
\]
则在下列输入下
\[
 \sup_{\sum t_e\le B}|C'_a-C_a|\ \longrightarrow 0 .                  \tag{1}
\]
B 可依赖所考察的固定物理时间。比如整层有 \(3V\) 面，每面取 \(t_e=B/(3V)\)。可以相邻、重叠平移、随格换位置。若用固定比例同时改动全部电面，总成本发散，不在 (1) 内。

采用原稿的 \(\beta\to\infty\)、固定词 \(C_a=O(1)\)、\(\log^+\|F\|_\infty=O(1+|\log a|)\)、空间格位移 v 的反射半范数 \(\|F-\tau_v F\|_{\rm OS}=O(a|v|)\)，以及每个**固定** N 的原归一化稳定性对至多 N 张面的改动位置和降幅一致。这里不把最新稿的自由能证明当作已经独立形式化的定理。原词输入见 [SOURCE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/d14ffbd32fed3f8ed51866ab69dd1009e35f17cc/research/propagated-inner-arms-2026-12-03/math_tools/handoffs/2026-12-03/star-deletion/SOURCE.md)。

## 2　原反射表示律与两种方向

设 \(\gamma_l(x)=I_{l+1}(x)/I_1(x)\)。把原切口按空间边的电表示 l 联合分解。磁半权保留在两侧，Gauss 投影与各中心卷积交换。对正的原配对以其总质量归一得到概率 \(\nu_F\)，恒等词用 \(\nu_1\)。记
\[
 H_l(t)=-\log[\gamma_l(\beta/(1+t))/\gamma_l(\beta)],\quad
 Y_l=\log[\gamma_l(2\beta)/\gamma_l(\beta)] .
\]
两者非负。写 \(R_t=\exp(-\sum_e H_{l_e}(t_e))\)，则
\[
 C'_a/C_a=E_{\nu_F}R_t/E_{\nu_1}R_t,\qquad
 E_{\nu_1}R_t\ge \prod_e(1+t_e)^{-3/2}\ge e^{-3B/2}.
\]
下端在原路径上来自每个面乘子
\(j(\beta)e^{(\beta-b_e)(1-P_e)}/j(b_e)\)，其中 \(j(x)=e^{-x}2I_1(x)/x\)，用 \(-(\log j)'(x)\le3/(2x)\)。这条不等式来自球面指数倾斜的 Gamma 比较。不能把路径乘子当作表示概率。若 \(C_a\to0\)，直接用 \(0\le C'_a\le e^{3B/2}C_a\) 完成。下文沿任意 \(C_a\) 有正下界的子列工作。

反向把任意一组 S 的耦合升至 \(2\beta\)，原路径乘子至多 \((2^{3/2})^{|S|}\)。由原反射律的同一展开，对 \(L_F=\log(\|F\|_\infty^2/C_a)\) 得
\[
 E_{\nu_F}\exp\Big(\sum_{e\in S}Y_{l_e}\Big)\le
 e^{L_F}(2^{3/2})^{|S|}.                                             \tag{2}
\]
这里只是积分上界，不必对加大耦合的模型另假设连续极限。

## 3　去掉单边的大表示尾

对任意一个 e，取半径 \(\lfloor a^{-1/3}\rfloor\) 内互异的平移组成 m 根边，\(m\asymp a^{-1}\)。在 (2) 对各子集以独立选择概率 \(u=e^{-K}\) 展开。由 Jensen
\[
 \frac1m\sum_{i=1}^m E_{\nu_F}\log(1+u(e^{Y_i}-1))
 \le L_F/m+\log(1+(2^{3/2}-1)u).
\]
左侧逐项上控 \(E_{\nu_F}(Y_i-K)_+\)。要从平均回到指定边，先把这个正部截在 \(M_a=(2A+4)(1+|\log a|)\)，其中 \(\|F\|_\infty\le a^{-A}\)，A 取非负。截去部分按 (2) 单边上端至多 \(2^{3/2}e^{L_F-M_a}\)。截断量对应一个介于 0 与 \(M_a I\) 之间的归一反射插入。把平移移到 F 上，差至多 \(2M_a\|F-\tau_vF\|_{\rm OS}/\sqrt{C_a}\)，一致趋零。故
\[
 \limsup_{a\to0}\sup_e E_{\nu_F}(Y_e-K)_+
 \le (2^{3/2}-1)e^{-K}.                                             \tag{3}
\]
恒等词也成立。特别地 \(Y\,1_{Y>2K}\le2(Y-K)_+\) 给出所需的一致可积性。没有用各电表示独立的假设。

## 4　单边从原强度到任意有限 t 的比较

这里给出全 l 的解析控制。由 [Bessel 方程](https://dlmf.nist.gov/10.25)及[递推](https://dlmf.nist.gov/10.29)，令
\(F_\nu(x)=xI_\nu'(x)/I_\nu(x),\ S_\nu=\sqrt{\nu^2+x^2}\)。
有 \(xF_\nu'=S_\nu^2-F_\nu^2\)，故 \(\nu\le F_\nu\le S_\nu\) 且 \(F_\nu\ge S_\nu-1\) 对 \(\nu\ge1\) 成立。上界从原点右侧的级数及首次接触比较得出，下界用 \(xS_\nu'\le S_\nu\le2S_\nu-1\)。

取 \(l\ge1,\ A=l(l+2),\ S=S_{l+1}+S_1,\ D=F_{l+1}-F_1\)。由
\[
 xD'=A-(F_{l+1}+F_1)D,\quad D(0)=l
\]
得 \(A/S\le D\le l\)。下界为递减的下解，或用积分因子从零的右极限比较。又有
\[
 D\le2A/S,\quad S\ge10\Longrightarrow D\le A/(S-5).
\]
第一式在 \(S\le6\) 用 \(l\le2A/S\)，在 \(S\ge6\) 比较上解 \(2A/S\)，其对数时间导数至少是自身的负值，右端至多为 \(-A+4A/S\)。第二式在 S=10 接上前一式，\(xS'\le S\le2(S-5)\)，右端至多 \(-3A/(S-5)\)。若起始 S 已超过比较点，直接用 \(D(0)=A/S(0)\)。l=0 时费用为零。

对 \(x\le y\)，\(S(y)/S(x)\le y/x\)，故 \(D(x)\le2(y/x)D(y)\)。在 \(x\in[\beta/(1+t),\beta]\) 和 \(y\in[\beta,2\beta]\) 分别按对数变量积分，得到
\[
 0\le H_l(t)\le4tY_l .
\]
若 \(Y_l\le K\)，由 \(Y_l\ge(\log2)A/S(2\beta)\) 得 \(l=O_K(\sqrt\beta)\)。在整个 \(x\in[\beta/(1+B),2\beta]\) 上 \(D(x)=(1+o(1))A/(2x)\)，误差对这些 l 一致。故
\[
 H_l(t)=(2+o(1))tY_l,\quad 0\le t\le B,\quad Y_l\le K,                 \tag{4}
\]
包括任意趋零的 t。这里只靠对数导数的一致估计，不能将每一面固定 t 的小量直接乘上全层面数。

## 5　把稠密微调化为有限随机抽样

令 \(Z_e=2\min(Y_e,K)\)。由 (3)、(4) 及指数在非负半轴上的 Lipschitz 界，对 \(\nu=\nu_F,\nu_1\) 均有
\[
 \lim_{K\to\infty}\limsup_{a\to0}\sup_{\sum t_e\le B}
 E_\nu |R_t-\exp(-\sum_e t_e Z_e)|=0.
\]
在尾部逐边用 \(6t_eY_e\,1_{Y_e>K}\) 即可。若 \(M=\sum t_e>0\)，预先独立抽 N 次，每次按概率 \(t_e/M\) 选边，给该边加 \(M/N\)。重复选到的边合并，得到 \(t'\)。它至多改 N 张面，总费用仍是 M。固定任意表示构型时，\(\sum t'_e Z_e\) 对 \(\sum t_e Z_e\) 无偏，均方根误差至多 \(2BK/\sqrt N\)。指数的平均差也受此界控制。这是证明中的随机近似，改动与原场独立。

对固定 N，由主控 (1) 和 \(C_a\) 的正下界，\(E_{\nu_F}R_{t'}-E_{\nu_1}R_{t'}\to0\)，对所有抽法一致。先固定 K 和 N 取原格极限，再令 N 增长、K 增长，得两种律在 \(R_t\) 上的期望差一致趋零。用第 2 节分母即证 (1)。

**边界。** 有限张删零仍由上游独立处理。这里没把一个未受控的稀有零事件与密集微调连乘。物理尺度上任一固定时距都可先用 (1)，再按原次序扩盒。这样的重新归一化微调本身不能支付额外的连续指数衰减。[有理 Bessel 与重叠支撑对照](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/cut-face-cost-2026-12-03/research/cut-face-cost-2026-12-03/math_tools/handoffs/2026-12-03/cut-face-cost/electric.py)是计算检查，整条极限推导仍需独立审阅。
