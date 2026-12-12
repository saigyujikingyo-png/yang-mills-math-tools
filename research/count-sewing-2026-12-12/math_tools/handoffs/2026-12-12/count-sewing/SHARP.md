# 只付三圆弯曲的四端上界

本页复核主控的正算子比较并给出两份估计。第一份用两端等高的斜率，第二份在正余宽内保留移动步长的平方。均在 [ANTIPODE](ANTIPODE.md) 的同一格、同一完整热迹上，第一份不要求 \(h\) 是偶数格。

## 1　同一时长

记 \(\tau=2w+h=R-2b,\ J=F(R-\tau)+F(R+\tau)-2F(R)\)。令
\[
 m=\frac{F(R-\tau)-F(R+\tau)}{2\tau},\quad
 C_s=e^{ms}K_s,\quad Z_*=\operatorname{Tr} C_R,\quad
 A=C_b/\sqrt{Z_*},\quad B=C_c/\sqrt{Z_*},\quad W=C_w\otimes C_w .
\]
\(A,B\) 作双片向量。\(M=\sqrt{AB}\) 为逐点根，\(u=(A+B)/2,\ r=u-M,\ v=A-B,\ D=(W-I)u\)。由 \(\langle A,WB\rangle=1\)，
\[
 H_4^2=2-2\langle M,WM\rangle
 =4\langle r,Wu\rangle-2\langle r,Wr\rangle-\tfrac12\langle v,Wv\rangle .
\]
逐点 \(2r\le |v|\)，\(2ru=r^2+v^2/4\)。\(W\) 为非负算子，所以
\[
 H_4^2\le \|v\|^2+4\|r\|\|D\|\le \tfrac32\|v\|^2+2\|D\|^2 .          \tag{29}
\]
用热概率 \(\nu_R\)，\(x=E-m,\ H=h|x|/2\)。写
\(p=\sinh(w|x|)\cosh H,\ q=\cosh(w|x|)\sinh H,\ z=\tanh(w|x|)\)。
在转移的实正谱上，向量范数已化为以 \(\nu_R\) 计的二次矩。\(D\) 的被积平方是 \(4p^2\)，\(v\) 的是 \(4e^{2wx}\sinh^2 H\le4(1+z)^2q^2\)。因为 \(p\ge zq\)，且 \(3(1+z)^2\le4+8z\)，
\[
   \tfrac34\|v\|^2+\|D\|^2\le4E_{\nu_R}(p+q)^2
       =E_{\nu_R}(e^{\tau x}+e^{-\tau x}-2)=2(e^{J/2}-1).
\]
令 \(H_{\rm circ}^2=2(1-e^{-J/2})\)，它是能谱在两个时长 \(R\pm\tau\) 的平方根差。在两半时长为格步时也等于真对径片律的平方根差。得到
\[
        H_4^2\le\min(2,\ 4(e^{J/2}-1))\le3H_{\rm circ}^2 .          \tag{30}
\]
末式按 \(e^{J/2}\le3/2\) 与其余情形分开。当 \(J=0\) 时直接成立。没有将 \(W\) 当作压缩算子。

## 2　利用额外的离散余宽

设 \(h>0\) 为整格时距。再让 \(j=-n,\ldots,n+1\)，\(n\ge1\)，
\[
 f_j=C_{b+jh}/\sqrt{Z_*},\qquad
 \tau'=2w+(4n+1)h<R,\quad J'=F(R-\tau')+F(R+\tau')-2F(R).
\]
本节改用 \(\tau'\) 定 \(m,C,Z_*\)，于是 \(\Delta^2:=2(e^{J'/2}-1)=E_\nu 4\sinh^2(\tau' x/2)\)。所有 \(f_j\) 都在正整数格步上，逐点非负。引入
\(M_*=\max_{1-n\le j\le n}|f_{j+1}-2f_j+f_{j-1}|\)。
对每个双端点有
\[
             r\le M_*+\frac{|v|}{n+1}.                              \tag{31}
\]
证明。不妨 \(f_0\ge f_1\)，另一种情形反向读表。设 \(a=|v|\)。若 \(a<M_*\)，用 \(r\le a/2\)。否则取最大 \(1\le j\le n\) 且 \(jM_*\le a\)。沿正向差分，
\(0\le f_{j+1}\le f_1-ja+j(j+1)M_*/2\)，故 \(f_0\ge(j+1)a/2\)。若 \(a>0\)，则 \(r=a^2/[2(\sqrt{f_0}+\sqrt{f_1})^2]\le a/(j+1)\)。当 \(j<n\) 时该量至多 \(M_*\)，当 \(j=n\) 时按第二项。\(a=0\) 时无需除法。

任一未越界的连续 \(q=2,3\) 阶差分，范数至多 \(q!\Delta/n^q\)。事实上，令 \(s=h|x|\)，谱乘子的绝对值至多
\[
 e^{\tau'|x|/2} e^{-ns}(1-e^{-s})^q
 \le \frac{q!}{n^q}e^{\tau'|x|/2}(1-e^{-ns})
 \le \frac{q!}{n^q}2\sinh(\tau'|x|/2).
\]
只用 \(e^{ns}-1\ge (ns)^q/q!\)。一个二阶差与至多 \(2n-1\) 个三阶差的绝对值和逐点盖住 \(M_*\)，故 \(\|M_*\|\le14\Delta/n^2\)。还得到
\(\|D\|\le\Delta,\ \|v\|\le\Delta/(4n+1)\)，后者从
\(e^{w|x|}\sinh(h|x|/2)\le\sinh(\tau'|x|/2)/(4n+1)\)
直接可见。代回 (29) 的第一个上端得
\[
             H_4^2\le 58\Delta^2/n^2 .                              \tag{32}
\]
这项估计保留固定物理余宽下的小步平方。若 \(h\to0\)，可选 \(n\asymp 1/h\) 且 \(\tau'<R\) 保持正余距。使用的压力差比 (30) 宽，不能借用较窄压力差的上端。该式不要求实时间的核逐点非负，只有差分表的整数步需要此性质。
