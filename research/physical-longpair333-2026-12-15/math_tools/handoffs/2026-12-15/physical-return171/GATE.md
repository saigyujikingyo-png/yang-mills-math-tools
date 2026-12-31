# 一步比较、比热上界和连续保和仍允许 \(\sqrt{m_A}\) 份的障碍

2026-12-17。RT72–82。这里是对**推理步骤**的反查。下例没有四维面作用、SH8 的混合 Hessian 或 [RT20](RETURN.md) 的时间边构造，不能判定原 Wilson 核的结论。相比 [XC25 末例](../physical-exchange170/DILUTE.md)，本例把慢过程放在给定守恒值后到达过渡区的费用上，伙伴的条件轴向密度在每个允许区间内始终有上下界。

## 1　各部分都用真实条件平均

给整数 \(b\ge16,\ M\ge2\)。一份状态 \((x,u,r)\) 有独立坐标
\[
 x\in[0,b+1),\quad
 \frac{d\pi}{dx}=p_i=\frac{2^{-i}+b^{-3}}{\sum_{l=0}^b(2^{-l}+b^{-3})}
                   \quad (i\le x<i+1),\quad
 u\sim {\rm Unif}(\mathbb R/\mathbb Z),\quad
 r\sim{\rm Unif}[0,1],\qquad \epsilon=b^{-8},\quad a=\epsilon/M.             \tag{RT72}
\]
总作用位置取 \(Y=x\)，标签 \(j=1+\lfloor Mu\rfloor,\ h=e_j\)。有
\[
 \operatorname{Var}Y\asymp1,\qquad h\perp\!\!\!\perp Y,\qquad
       \Pr(x\ge b/2-2)\le C b^{-2}.                               \tag{RT73}
\]
方差下端只用单位箱内方差，上端用 \(\sum_i (i+1)^2 p_i\le C\)。下文所有常数独立于 \(M\)，它可趋于无穷。

\(Q_0\) 只重抽 \(r\)。\(Q_1\) 在 \(x\ge b\) 时给 \(x\) 重抽 \(u,r\)，在 \(x<b\) 时给 \(x\) 与 \(u+a r\pmod1\) 重抽，亦即新 \(r'\) 在 \([0,1]\) 上均匀，\(u'=u+a(r-r')\pmod1\)。二者均为正交条件期望，\(K=Q_0Q_1Q_0\) 的固定空间**恰为** \(x\) 的函数。给 \(x<b\) 时先去掉 \(r\)，圆上第 \(l\ne0\) 个 Fourier 模的乘子为 \((\sin(\pi l a)/(\pi l a))^2<1\)。没有另设稀有开关。最上箱之外的角位移很小，按平衡律标签跨界概率至多 \(2Ma=2\epsilon\)。最终上界单列 \(m\epsilon\) 的代价。

按两种颜色 \(c=0,1\) 将单位箱 \(I_i=[i,i+1)\) 分组，把 \(I_i,I_{i+1}\) 在 \(i\equiv c\pmod2\) 时合为一个区间，未配的首末箱各自一个区间。\(P_c\) 给定本区间、\(u,r\)，按原律重抽 \(x\)。对两份允许各自选 \(c,d\)，\(P_{\diamond,cd}\) 给定各自区间、两份 \(u,r\) 以及 \(x+x'\)，重抽 \(x,x'\)。每份区间长一或二，条件密度在区间内介于 \(1/3,1\) 之间（忽略端点）。给和时是两个条件密度之积在可达线段上的归一化。定义
\[
 R=K\,\tfrac12(P_0+P_1)K,\qquad
 T=(K\otimes K)\,\tfrac14\sum_{c,d}P_{\diamond,cd}\,(K\otimes K).
 \tag{RT74}
\]
在偶数 \(n\) 份上每轮均匀完美匹配，使用 [RT1](MATCH.md) 的积核。全程没有换新伙伴样本。允许交叉颜色保证任一内点附近均能沿和超平面作局部转移。还可把两个同色各给 \(3/8\)，两个交叉色各给 \(1/8\)，以下常数不变阶。

任一固定函数被每份的 \(K\) 固定，故只读 \(x_1,\ldots,x_n\)，又被所有对的区间保和期望固定。对固定总和的相对内部，每一点在每个坐标都可选一个含该点的开区间。任两坐标的转移方向 \(e_i-e_j\) 都在局部可用，沿这些线的条件密度在内点为正。用有理小盒、Fubini 和局部弱导数即得函数在连通总和截面上几乎处处常值。故固定空间恰为总和函数。没有额外守恒的标签或隐藏位。

## 2　加性反号的一步下端

对任意平方可积 \(f\)，\(Jf=f(U)-f(U')\)，有
\[
 \|(1-P_{\diamond,cc})Jf\|^2\asymp\|(1-P_c)f\|^2,\qquad
 \langle Jf,(I-T)Jf\rangle\asymp\langle f,(I-R)f\rangle .            \tag{RT75}
\]
证明第一式，给定区间和其它坐标为 \(O\)，写 \(p_O,F_O\) 为相对左端的密度和 \(f\) 的读数。对 \(0<t<1/2\)，按 [DK30](../physical-dirac170/STEP.md) 取 \(w_O(z,t)=\min(p_O(z),p_O(z-t))\)。\(\int w_O\ge1/6\) 对每个外部成立。两份同律独立，反号差内是加号，故亏损控制
\[
 E_O\int_0^{1/2}\int w_O(z,t)|F_O(z)-F_O(z-t)|^2\,dz\,dt .
\]
在长一或二的区间内等分成四或八段。段内与邻段的两点距离至多 \(1/2\)，各段质量有固定下端。先用段内差控制各段方差，再沿相邻段均值用至多七次望远镜，便控制 \(E\operatorname{Var}(f\mid O)\)。上端来自放开保和条件。第二式用同色的正比例及 \(K\otimes K\) 作用于 \(Jf\) 恰为 \(J Kf\)。交叉色上端用两个区间独立重抽。这个例子即使所有局部区间都好，仍有下节的限制。

## 3　单份时间

以单份正收缩 \(R\) 的真实更新记
\[
       p(m)=\langle h,(1-R^m)h\rangle,\qquad
       m_A=\min\{m\ge1:p(m)\ge1/4\}.
\]
也可在定义中改用 \(e^{-m(I-R)}\)，以下量阶相同。则
\[
                            m_A\asymp b^4 .                       \tag{RT76}
\]
给一个截断 \(\xi(x)\)，在 \(x\le b/2\) 为一，在 \(x\ge b\) 为零，中间线性。\(h_\xi=\xi(x)e_j\) 的平方误差至多 \(C b^{-2}\)。\(Q_0\) 不动它，\(Q_1\) 至多付 \(C\epsilon\)，\(P_c\) 只在 \(x\ge b/2-2\) 时可能付 \(C/b^2\)。对固定长投影串用望远镜，或对 \(K P_c K\) 在中间断开，得
\[
        p(m)\le C[b^{-2}+m(b^{-4}+\epsilon)] .                    \tag{RT77}
\]
这给下端。

反向令 \(v_i(u)\) 是 \(f\) 给定箱与 \(u\) 后的均值。记 \(E(f)=\langle f,(I-R)f\rangle\)。恒等式
\(E(f)=\langle f,(1-K^2)f\rangle+\tfrac12\sum_c\|(1-P_c)K f\|^2\)
给出 \(E(f)\ge\langle f,(1-K)f\rangle\)，且控制两种 \(\|(1-P_c)f\|^2\)。\(K\) 控制给 \(x,u\) 后的 \(r\) 方差及最上箱给 \(x\) 后的 \(u\) 方差。先对 \(r\) 作平均，\(P_c\) 控制箱内方差和相邻箱的均值差，故
\[
 E_{u}\sum_{i<b}p_i|v_{i+1}(u)-v_i(u)|^2
             +p_b\operatorname{Var}_u v_b(u)
             +\|f-v_i(u)\|^2
 \le C E(f).                                                      \tag{RT78}
\]
因为相邻箱质量比在 \([1/2,1]\)。沿每个 \(u\) 到顶箱，Cauchy 的电阻和至多 \(\sum_{i<b}p_i^{-1}\le C b^4\)。顶箱再付 \(p_b^{-1}\le C b^3\)。于是 \(\operatorname{Var} f\le C b^4 E(f)\)，即 RT76 的上端。单份标签与总作用位置完全独立，在任意时刻标签中心化的子空间与仅含 \(Y\) 的子空间都由 \(R\) 约化。因此按 DK16 型的回归，扣除 \(Y\) 的函数不会减少标签损失。

## 4　真正保和后的时间

置 \(\bar x=E x\)，总和的典型事件
\(\mathcal E=\{|\sum_i(x_i-\bar x)|\le b/8\}\)。它沿每条真实路径严格不变。由 RT73，
\[
 \Pr(\mathcal E^c)\le C n/b^2,\qquad
 \Pr(\mathcal E,\ x_i\ge b/2-2)\le C n/b^4 .                      \tag{RT79}
\]
后式因该 \(x_i\) 出现时其余 \(n-1\) 份的居中和须小于 \(-c b\)，它在未条件化的乘积平衡律上独立于该 \(x_i\)。取 \(b\) 充分大即可。

在 \(v=Jh\) 或 \(B=e_{j_1}\wedge e_{j_2}\) 上用同一试验
\(\widehat v={\bf1}_{\mathcal E}\xi(x_1)\xi(x_2)v\)。有
\[
 \|v-\widehat v\|^2\le C n/b^2,\qquad
 \langle\widehat v,(1-T_n)\widehat v\rangle
                 \le C(n/b^6+\epsilon).                          \tag{RT80}
\]
固定匹配内仅头两份的配对有贡献。每轮 \(K\) 在顶箱换号时 \(\xi=0\)，在其它地方按平衡律换号概率至多 \(2\epsilon\)。中间保和期望每份坐标只在自身长度至多二的区间内改变，若截断变动，原坐标至少 \(b/2-2\)。在 \(\mathcal E\) 上按 RT79，平方代价 \(C b^{-2}\) 再乘 \(C n/b^4\)。可直接用该步平稳路径的三段平方三角，未用后续伙伴独立。

因此对全部 \(m\ge1\) 有
\[
 \boxed{\quad
 \langle Jh,(1-T_n^m)Jh\rangle+1-\Gamma_m^{(n)}
 \le C\left[n/b^2+m(n/b^6+b^{-8})\right] .
 \quad}                                                           \tag{RT81}
\]
等概率时 \(1-\Gamma_m^{(n)}=\langle B,(1-T_n^m)B\rangle/(1-1/M)\)，末端换号扣负票。特别
\[
        n=o(\sqrt{m_A})\quad\Longrightarrow\quad
               1-\Gamma_{m_A}^{(n)}\longrightarrow0.             \tag{RT82}
\]
充分小的固定 \(c>0\) 下 \(n\le c\sqrt{m_A}\) 也会给定量小上端。这里的量阶是对**必要份数**的反查，没有证明在 \(n\asymp\sqrt{m_A}\) 充分。普通标签的失配与保和后的失配分离，原因是转移状态所在的高作用位置须由其余份共同承担。这个模型不能否定原四维 Wilson 在固定两份时的正损失。它指出只补一步 DK28、常阶比热、连续保和热浴、精确固定空间及标签对作用量的不可预测性，仍缺少对真正过渡区的控制。
