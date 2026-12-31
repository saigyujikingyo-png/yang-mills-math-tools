# 把真整数和深谱权重同时放回原热迹

沿 [N9–10](Angle.md) 的同史输入和限序。\(p_x\) 为同一只增长截面 \((T,1,1)\) 上的热律。\(P=(k,\ell_1,\ell_2)\) 是三维**整数**。记
\[
 D_n=-2E_{p_1}\mu/L,\quad B_n=\max(D_n,1/3,1-2q_0/a_n),
 \qquad q_0=P_{\rm unit}(\infty,\infty,1,1),\quad a_n=A_n(1).
\]
\(B_n=O_m(1),\ B_n-D_n=O_m(T^{-1/2})\)，见 [#302 Heat](../physical-peakturn302/Heat.md)。\(T=m L+O_m(1/X)\)，\(T a_n=L+O_m(1)\)。\(m\) 先固定。以下两条结论各有适用范围。

## S1　每只晚下穿峰，主要热动量范围内的原权

取 \(0<\epsilon<1/6\) 固定，或取 \(\epsilon=(\log T)^{-1/8}\) 缓慢下降。对充分晚的下穿峰有常数 \(C_m,c_m>0\) 使
\[
\begin{split}
 \mathcal B=\{&-C_mT\le\mu\le -(B_n-\epsilon)L,\\
  & |k|\le C_m\epsilon^{-1/2}T^{3/2},
          \quad |\ell|\le C_m\epsilon^{-1/2}\sqrt T\}.
\end{split}
\]
则有
\[
 p_1(\mathcal B)\ge c_m\epsilon.
 \tag{S1}
\]
更具体地，在此盒内能选至少 \(c_m\epsilon\sqrt T\) 个互不交的宽一预列格，每格各有一组三维**精确**整数 \(P_J\)，可随格改变，满足
\[
 \begin{split}
 p_1\{\mu\in J,\ P=P_J,\ \mathcal B\}
       &\ge c_m\epsilon^{5/2}T^{-7/2},\\
 \#\{\mu\in J,\ P=P_J,\ \mathcal B\}
       &\ge c_m\epsilon^{5/2}T^{-7/2} X^{1+B_n-\epsilon}.
 \end{split}                                                       \tag{S2}
\]
边界格可先删除。两式没有要求所选 \(P_J=0\)。

**证明。** 令 \(Y=-\mu/L\)。按 [#302 OB4](../physical-peakturn302/Axis.md)，可取一份质量 \(1/2-o(\epsilon)\) 的子测度在 \(|Y|\le\lfloor(\log L)/10\rfloor^{-1/4}=o(\epsilon)\)。由半时热迹上端 \(Z(T,1/2)\le e^{C_m T}\)，\(\mu<-D_mT\) 对 \(E_{p_1}|Y|\) 的贡献在 \(D_m\) 足够大时指数小。将其余质量分成 \(Y<B_n-\epsilon\) 和 \(Y\ge B_n-\epsilon\)。前一部即便占余下全部，均值贡献至多 \((1/2+o(\epsilon))(B_n-\epsilon)\)。总均值为 \(D_n/2=B_n/2+o(\epsilon)\)，因此后一部在 \(\mu\ge-D_mT\) 的质量至少 \(c_m\epsilon\)。

按 N9 和 [I6](../physical-rootmarks308/Thermal.md)，选 \(C_m\) 充分大，动量剪尾损失至多这份下端的一半。纵向的附加项为 \(O(C_m^{-1}\sqrt{\epsilon/T})=o(\epsilon)\)。这证 S1。该负带每宽一格全部热权至多 \(C_m/\sqrt T\)，用 [#302 L1](../physical-peakturn302/Negative.md) 和 \(e^{Ta_n}\le Z(T,1)\)。删除两个边界格和 \(\mathcal B\) 内质量小于 \(c'_m\epsilon/T\) 的全部格，\(c'_m\) 充分小，仍保留 \(c''_m\epsilon\) 质量。故至少留下所述格数。每格动量容量至多 \(C_m\epsilon^{-3/2}T^{5/2}\)。取该格热权最大的一组，再乘回 \(Z(T,1)e^{(B_n-\epsilon)L}\)，给出 S2。

## S2　慢缩负带上，精确全零与总负尾有相同的对数主项

此节取 [#307 T1](../physical-axialband307/Tilt.md) 的同一子列和好点 \(x\)，按需继续放慢 \(\eta_n=T^{-o(1)}\downarrow0\)。令
\[
 \delta=1-x\in[\eta_n,2\eta_n],\quad v=A_n'(x)=s-b\delta+o(\delta),
 \quad I_n(x)=a_n-A_n(x)-\delta v=(b/2+o(1))\delta^2 .
\]
这里 \(s\le -B_*/m,\ b>0,\ B_n-B_*=o(\eta_n)\)。取 \(W=\sqrt{T\log T}\)。则
\[
 \boxed{\quad
 -T I_n(x)-C(\delta W+\log T)
 \le \log p_1\{\mu\le Tv,\ P=0\}
 \le \log p_1\{\mu\le Tv\}
 \le -T I_n(x)+C .
 \quad}                                                            \tag{S3}
\]
下端对 \( [Tv-CW,Tv]\) 内某个预列宽一格也成立。常数可依 \(m\) 和所选极限芽，对全体好点统一。该格完全位于
\[
           [-D_mT,-B_n L-c T\eta_n],
\]
其中精确全零整数计重至少 \(X^{1+B_n}e^{c T\eta_n}\)。同一批可取至少 \(c T\eta_n/W\) 个互不交格。S3 给的是对数精度，未给全零扇区的相对误差公式。作为比较，[#308 CH11](../physical-rootmarks308/Counts.md) 对每只晚峰都适用，在 \(R=T\eta_n\) 处给 \(e^{-C_m R}\) 的全零原权下端。这里在 T1 的选列上给出 \(e^{-(b/2+o(1))T\delta^2}\)。

**证明。** 由 [#307 证明 (7)–(11) 及 §2.2](../physical-axialband307/Proof.md)，固定 \(H>0\)，在 \(|u|\le 2H W/T\) 有
\[
 \log Z(T,x+u)
       =T(A_n(x)+v u+b u^2/2)+o(Tu^2)+O_m(1).                 \tag{S4}
\]
确实这些点留在 \(J_{\eta_n}\) 的稍小内段上。以 \(x\) 为中心做 (11) 即够，**移动后的点不用再次选为好点**。首值与峰头总迹之间的因子夹在固定常数之间，故余下 \(O_m(1)\)。这里使用的是各固定段先取好点与 (8) 的一致误差，再对角放慢。只用 (12) 的固定紧集收敛不足以作此放大。

取 \(h=H W/T,\ x'=x-h\)。记 \(M=\mu-Tv\)。对 \(\sigma=\pm1\)，由 S4，
\[
 \log E_{p_{x'}}\exp[(\sigma h/2)(M+bTh)]
       =(b/8+o(1))Th^2+O_m(1).
\]
因而两侧 Chernoff 给
\[
 p_{x'}\{|M+bTh|\ge bTh/2\}
          \le C_m\exp[-(b/8+o(1))Th^2]\le T^{-7},
\]
先取 \(H\) 充分大。\(A_n(x')\ge a_*>0\) 对固定 \(m\) 成立，故由 N10，区间
\[
            [Tv-3bTh/2,\ Tv-bTh/2]
\]
中精确全零的 \(p_{x'}\) 质量仍至少 \(c_m T^{-5/2}\)。按固定半开格分割，有一格至少分得 \(c T^{-3}/\sqrt{\log T}\)。区间两端即使外扩一，整格依然在 \(Tv\) 之下。选该格后才撤去倾斜。对其中保留的每个编号，
\[
 \log\frac{p_1(i)}{p_{x'}(i)}
 =\log Z(T,x')-\log Z(T,1)+(\delta+h)\mu_i
 =-T I_n(x)+O(\delta W+\log T).
\]
这给 S3 下端。直接用 \(Z(T,x)e^{\delta Tv}/Z(T,1)\) 上控总尾即给上端。撤去热权另乘 \(Z(T,1)e^{-Tv}\)，利用
\[
 -Tv\ge B_n L+(b-o(1))T\eta_n,\qquad
 T I_n(x)+O(\delta W+\log T)=o(T\eta_n)
\]
即得计重。好斜率遍历一段总长至少 \(b\eta_n/2\) 的集合，取间隔大于 \(2CW/T\) 的极大分离组即有上述格数。

S3 可以单独用 [CH2](../physical-rootmarks308/Chirp.md) 代 N10，此时撤回前分到的单格下端少 \(T^{1/2}\)。S1–2 中的 \(5/2\) 次动量容量则用到了 N9。检验 S3 时若沿同一 T1 选列，某一合格阈值的全零原尾上端比 \(\exp[-T I_n(x)]\) 再少固定的 \(\exp(-c T\delta^2)\) 因子，即与下穿反设冲突。这里仍是增长截面的归首高能。未把原格的深负窗解释为原短截面的近零根，也未假定筛能后的角迹非负。
