# 只用实热迹判定固定层，再用正多项式提高第二簇精度

2026-12-31。接本轮 Pressure、Rigidity、Mass。对一张固定的普通表写
\[
 F(t,s)=e^{-bts}Z(t,s)=\sum_i e^{-t d_i(s)}=F(s,t),\qquad
 B(s)=-d_1(s)\ge0 .
\]
指数按重数升序，缺位补无穷，每份权的系数为一，全部正时热迹有限。本页始终用**未扣平台**的 \(F\)。表、\(b\) 和两根旁观边均固定，先在同一原史取得全部相容有限读数，再改变长度。本页所有常数和起效长度均可依赖这张表。

## 结果

第 1–3 节只用上述普通实热迹、\(B\) 非增和充分大 \(s\) 时 \(B(s)\le C e^{-cs}\)。在原稿由 Pressure (1) 得到最后一项。对角迹有整数极限 \(J\ge1\)。若 \(B\) 有零点，则充分大的普通空间上前 \(J\) 份偏差精确为零，下一份至少线性远离。沿全轴恢复平凡角色的精确直线仍用 Rigidity §3 的行列式。

两种情形都记
\[
 g(s)=d_{J+1}(s),\qquad a_s=-\sum_{i\le J}d_i(s),\qquad
 b_s=\tfrac12\sum_{i\le J} d_i(s)^2 .
\]
若 \(B>0\)，则存在 \(0<M<\infty\)，使
\[
 \boxed{\begin{aligned}
 g(s)&=M+O\!\left((\log s/s)^2\right),\\
 e^{Ms} b_s&\longrightarrow b_\infty\in[0,\infty),\qquad
 B(s)\le C e^{-Ms/2}.
 \end{aligned}}                                                    \tag{A}
\]
当 \(J=1\) 时 \(e^{Ms}B(s)\) 有有限非负极限。当 \(J=2\) 时 \(e^{Ms/2}B(s)\to\sqrt{b_\infty}\)。在 Pressure 的前件下，\(J\) 与其零斜率份数相等，\(M\ge L\)。

第 4 节加入 Mass (34)、(40)–(41) 的同史换基和角色输入。对每个允许的双横空间缝 \(\psi\)、任意 \(j'\in\mathbb Z^2\) 和 \(r\bmod q\)，令 \(g^\psi_r(S;q,j')\) 为第 \(J\) 份以外在 \((1,j')/q\) 上取值 \(e^{2\pi i r/q}\) 的最小偏差。则
\[
 \boxed{
 M-C(\log S/S)^2\le g^\psi_r(S;q,j')
        \le M+C(q\log S/S)^2,\qquad 2\le q\le S/(C_0\log S).
 }                                                                  \tag{B}
\]
因此每个固定编号 \(J+k\) 的误差均为 \(O_k((\log S/S)^2)\)。对普通压强另有
\[
               \boxed{ B(s)\ge c\,e^{-Ms}/\sqrt{s\log s}. }          \tag{C}
\]
特别地，同层无界序列上的超指数小点只能在精确支。上述结论不能给出原峰 \(S\asymp T\) 的统一起效长度，也不确定四维无限体积指定相质量。

## 1　对角迹先分出整数份，再得到正间隔

对 \(y\ge x\)，两次沿热时逐项控制得
\[
 F(y,y)\le e^{(y-x)(B(x)+B(y))}F(x,x).
\]
从 \(x\) 翻倍，末段止于 \(y\)，则总指数至多 \(Cx e^{-cx}\)。因此 \(F(x,x)\ge1\) 有界，取下极限再用同一不等式可知极限 \(J\) 存在，并有 \(F(x,x)\ge J-O(e^{-c' x})\)。以下正指数常数可缩小。对任意固定 \(\lambda\ge1\)，
\[
 e^{-(\lambda-1)x B(\lambda x)} F(\lambda x,\lambda x)
 \le F(\lambda x,x)\le e^{(\lambda-1)xB(x)} F(x,x).
\]
故 \(F(\lambda x,x)\to J\)，且有同样的指数下端 \(J-O(e^{-c'x})\)。

置 \(z_i=e^{-x d_i(x)}\)，则
\[
 \sum_i z_i(1-z_i)^2=F(x,x)-2F(2x,x)+F(3x,x)\to0 .
\]
小于 \(1/2\) 的全部项的 \(z_i\) 和趋零，其余项份数有界且一致趋一。故整数份数最终等于 \(J\)，
\[
 x\max_{i\le J}|d_i(x)|\to0,\qquad xg(x)\to\infty .
\]
从现在起记 \(Q_x(u)=\sum_{i>J}e^{-u d_i(x)}\)，\(A_x(u)=\sum_{i\le J}(e^{-u d_i(x)}-1)\)。由 \(F(2x,x)\) 的下端以及负偏差不小于 \(-B(x)\)，
\[
 \sum_{i\le J}(1-e^{-2x d_i(x)})_+
         \le C e^{-c'x}+Q_x(2x).                                   \tag{1}
\]
取 \(t=2s\)。用 \(Q_t(s)=A_s(t)-A_t(s)+Q_s(t)\)，以 \(B(s)\) 上控 \(A_s(t)\)，以 (1) 上控 \(-A_t(s)\)，得
\[
 Q_t(s)\le C e^{-c's}+Q_t(2t)+Q_s(2s).
\]
这里 \(Q_t(2t)\le e^{-(2t-s)g(t)}Q_t(s)=o(1)Q_t(s)\)，可吸收。又 \(Q_s(2s)\le F(s/2,s)e^{-3s g(s)/2}\)，由换轴知前因子有界。保留一份即得
\[
 g(2s)\ge\min(c',3g(s)/2)-C/s .
\]
因 \(s g(s)\to\infty\)，充分大后下端至少为 \(\min(c'/2,5g(s)/4)\)。在某固定大区间 \([s_*,2s_*]\) 上由 \(s g(s)\ge1\) 起步，逐次翻倍得到 \(g(s)\ge c_1>0\) 于所有充分大的 \(s\)。回用 (1)，\(Q_x(2x)\le F(x,x)e^{-xg(x)}\)，遂有
\[
       \max_{i\le J}|d_i(x)|\le C e^{-c_2x}.                       \tag{2}
\]
缺位时上述无穷偏差对应零权，所有不等式仍成立。

若 \(B\) 有零点，充分大的固定 \(s\) 上全部 \(d_i(s)\ge0\)。令 \(t\to\infty\)，则 \(F(t,s)\) 趋零偏差重数，而 \(F(s,t)\) 仅前 \(J\) 份即趋 \(J\)。由正间隔，长端恰有这 \(J\) 份精确为零。两向同时减去 \(J\) 得 \(e^{-s g(t)}\le F(1,s)e^{-(t-1)g(s)}\)，证明线性下端。

## 2　严格正支的纯实证明

**第一步。** \(g(Y)\) 最终有限且 \(g(Y)=o(Y)\)。固定 \(v>0\) 及任意大的固定 \(s>v\)。因 \(B(s)>0\)，
\[
 e^{Y B(s)}-J-o(1)\le Q_Y(s)
       \le F(v,v)e^{(Y-v)B(v)-(s-v)g(Y)}.
\]
左端用 \(F(Y,s)=F(s,Y)\) 和 (2)。故 \(\limsup g(Y)/Y\le B(v)/(s-v)\)。固定 \(v\) 再送 \(s\to\infty\) 即得。

**第二步。** 令 \(G=g(Y)\)，取 \(s=\alpha Y/G\)，固定 \(\alpha>0\) 充分小使 \(s\le Y/4\)。第一步给 \(s\to\infty\)。这里不预设 \(Y e^{-c_2s}=o(1)\)。先注意
\[
 A_s(Y)=Q_Y(s)+A_Y(s)-Q_s(Y)
                \ge e^{-\alpha Y}-C e^{-c_3Y}\ge \tfrac12 e^{-\alpha Y}.
\]
其中 (2)、\(Q_s(Y)\le F(s,s)e^{-(Y-s)g(s)}\) 给固定 \(c_3>0\)，选 \(\alpha<c_3/2\)。函数 \(t\mapsto A_s(t)\) 凸且 \(A_s(0)=0\)，所以 \(Y\le t\le2Y\) 上 \(A_s(t)\ge A_s(Y)\)。再交换回来，\(Q_t(s)\ge \tfrac14 e^{-\alpha Y}\)。任取固定大 \(v\)，充分大后 \(v<s\)，得
\[
 g(t)\le\frac{\alpha Y+2YB(v)+O_v(1)}{s-v}
       =G\,\frac{1+2B(v)/\alpha+O_v(Y^{-1})}{1-v/s}.
\]
先选 \(v\) 使 \(2B(v)/\alpha\) 足够小，再令 \(Y\) 充分大，右端至多 \(2^{1/4}G\)。在二幂段迭代有 \(g(t)=O(t^{1/4})\)。

**第三步。** 现在 \(s\gg Y^{3/4}\)。对 \(Y/2\le t\le3Y\)，Taylor 展开及两向交换给
\[
 Q_t(s)=t a_s+t^2 b_s+
 O\!\left(Y^3 b_s e^{-c_2s}\right)+O(e^{-c_3Y}).                   \tag{3}
\]
可事前统一缩小 \(c_3\)，再取 \(\alpha<c_3/2\)。记 \(W=Y|a_s|+Y^2 b_s\)。在 \(t=Y\) 的下端 \(e^{-\alpha Y}\) 强制 \(W\ge c e^{-\alpha Y}\)，故 (3) 的误差为 \(o(W)\)。在 \(Y/2\) 用非负性，得 \(Y a_s\ge -Y^2 b_s/2-o(W)\)。于是 \(Q_t(s)\asymp W\) 于 \([Y,2Y]\) 一致成立。

取 \(v=C_4\log Y\) 使 \(2Y B(v)\le1\)，由对角迹上端得到 \(F(v,t)\le C\)。令 \(D=-\log W\)，则
\[
  \frac{D-C}{s}\le g(t)\le\frac{D+C}{s-v},\qquad
        0\le D\le \alpha Y+C.
\]
左边用了至少一份的整数系数。故全段振幅 \(O(\log Y/\sqrt Y)\)，沿二幂段可求和，公共端点使 \(g(t)\to M\in(0,\infty)\)。此时仍用同一 \(s=\alpha Y/G\asymp Y\)，振幅已为 \(O(\log Y/Y)\)，即 \(g(Y)=M+O(\log Y/Y)\)。

最后固定 \(0<\theta<1/4\) 使 \(2\theta(M+1)<c_3\)，改取 \(s=\theta Y\)。由 \(Q_Y(s)\ge e^{-(M+1)s}\) 重做 (3) 后的比较，得 \(D=Ms+O(\log s)\)。因 \(Y=s/\theta\)，覆盖所有充分大的 \(s\)，特别
\[
  |a_s|+b_s\le s^C e^{-Ms},\qquad B(s)\le \sqrt{2 b_s}.
                                                                    \tag{4}
\]
同时 \(2JYB(s)\ge A_s(Y)\ge cW\)，得 \(B(s)\ge s^{-C}e^{-Ms}\)。这从实迹独立恢复了 Mass (35) 和 Rigidity (27) 的正支，无需预用复行列式的增长估计。

## 3　正多项式把实轴比较延长到平方尺度

**外推引理。** 写 \(U_X(n)=\sum_{i>J} e^{n(m-d_i(X))}\)，允许在一侧只取若干指定副本。设在连续整数 \(N\le n\le N+k\) 上有
\[
 U_A(n)=c_1 U_B(n)+c_2 U_C(n)+O(\varepsilon),\qquad c_1,c_2\ge0.
\]
若 \(A,B\) 的节点 \(x=e^{m-d}\) 均在 \([0,1]\)，则对任意正整数 \(D\)，
\[
 U_A(N+D)\ge c_1 U_B(N+D)
          -4e^{-k^2/D}U_A(N)-O(7^k\varepsilon).                    \tag{5}
\]
这里对 \(C\) 表节点只要求非负。若 \(c_2=0\)，两侧绝对误差可用 \(4e^{-k^2/D}(U_A(N)+c_1U_B(N))+O(7^k\varepsilon)\)。

事实上取 \(X\) 服从参数 \(2D,1/2\) 的二项分布。展开 \(\cos^{2D}(\phi/2)\) 得
\[
 x^D=\sum_{j=0}^D \Pr(|X-D|=j)\, T_j(2x-1),\qquad
 x=(1+\cos\phi)/2 .
\]
尾系数和 \(p=\Pr(|X-D|>k)\le2e^{-k^2/D}\)，由 \(\mathbb E e^{u(X-D)}=\cosh(u/2)^{2D}\le e^{Du^2/4}\) 分别对两侧取 \(u=\pm 2k/D\)。截到 \(j\le k\) 并加常数 \(p\)，所得 \(P\) 在 \([0,1]\) 上夹在 \(x^D\) 和 \(x^D+2p\) 之间，在 \(x>1\) 上各 \(T_j(2x-1)\) 皆正。由三项递推，\(\|T_j(2x-1)\|_1\le7^j\)，故 \(\|P\|_1\le 7^k\)。以 \(x^N P(x)\) 组合各式并舍去非负的 \(C\) 项即证。无需分开重根或预设根距下界。

**两条正组合。** 取充分小的固定 \(\theta>0\)，\(n\in[\theta Y,2\theta Y]\)。对 \(t\in\{Y/2,Y,2Y,3Y\}\) 定义 \(V_t(n)=e^{Mn}Q_t(n)\)。由 (3)–(4)，
\[
 V_t(n)=e^{Mn}(t a_n+t^2 b_n)+O(e^{-\eta Y}),\qquad \eta>0 .
\]
这里短边的三次余项乘 \(e^{Mn}\) 后是 \(Y^{O(1)}e^{-c_2 n}\)，长边两项先给 \(O(e^{-c_3Y})\)，取 \(2\theta M<c_3/2\)。消去线性、二次两项得到
\[
 \begin{aligned}
 V_{2Y}(n)&=V_Y(n)+\tfrac13 V_{3Y}(n)+O(e^{-\eta Y}),\\
 V_Y(n)&=\tfrac16 V_{2Y}(n)+\tfrac43 V_{Y/2}(n)+O(e^{-\eta Y}).
 \end{aligned}                                                       \tag{6}
\]
取 \(m=\min(g(Y),g(2Y))\)，乘 \(e^{(m-M)n}\)，该因子至多 \(Y^{O(1)}\)。置 \(N=\lceil\theta Y\rceil\)、\(k=\lfloor\kappa Y\rfloor\)，固定 \(\kappa<\theta/2\) 使 \(\kappa\log 7<\eta/2\)。各侧 \(U_t(N)\le Y^C\) 由 (4) 或 \(v=C_4\log Y\) 的热迹界给出。取 \(D=\lfloor c k^2/\log Y\rfloor\) 且 \(c\) 充分小，(5) 的总损失为 \(o(1)\)。

在 (6) 中取右边第一项对应 \(m\) 的一式。该项在 \(N+D\) 的权和至少为一份，乘系数后至少 \(1/6\)，而左侧至多 \(Y^C e^{-D|g(Y)-g(2Y)|}\)。因此
\[
 |g(Y)-g(2Y)|\le C\log Y/D\le C(\log Y/Y)^2 .
\]
沿二幂求和得到 (A) 第一行。

**去掉压强上端的多项式。** 取 \(x\) 大，\(x\le s\le2x\)，同取 \(t=e^{\gamma x}\)，其中 \(0<\gamma<M/4\)。用 (4) 得 \(t\max_{i\le J}|d_i(s)|\le e^{-c x}\)。由两向交换、(2) 及 \(Q_s(t)\le F(s,s)e^{-(t-s)g(s)}\)，
\[
 t^{-2}e^{Ms}Q_t(s)=e^{Ms}b_s+O(e^{-c'x}).
\]
确实一次项至多 \(s^C/t\)，三次余项至多 \(Cs^C t\max|d_i(s)|\)，其余两项在 \(t\) 上指数小。另一方面
\[
 e^{Ms}Q_t(s)\le e^{(s-x)(M-g(t))} e^{Mx}Q_t(x).
\]
只需第 2 节的 \(g(t)=M+O(\log t/t)\)，乘子至多 \(1+O(e^{-c''x})\)。记 \(f(s)=e^{Ms}b_s\le s^C\)，则 \(f(s)\le f(x)+O(e^{-c'''x})\)。从 \(x\) 翻倍再接末段，可知 \(f\) 有界且上极限不超过下极限。这证明 (A) 第二行。若 \(J=1\)，由 (4) 的一次项已知 \(B(s)\le s^C e^{-Ms}\)，将 \(t^{-2}\) 改为 \(t^{-1}\)，二次项亦指数小，同法得 \(e^{Ms}B(s)\) 有限收敛。若 \(J=2\)，两个 \(e^{Ms/2}d_i(s)\) 的和趋零，平方和趋 \(2b_\infty\)，且第一份非正，结论随即成立。

## 4　所有有限纵余类与压强下端

此处沿用 Mass §4 的同一组固定表前件，特别是前 \(J\) 份角色平凡、斜表首簇的 (34) 及换基。令
\[
 Q^\psi_{S,r}(n)=
 \sum_{\substack{i>J\\ \chi_i^\psi((1,j')/q)=e^{2\pi i r/q}}}
                   e^{-n d_i^\psi(S)} .
\]
固定充分小的 \(\theta>0\)，置 \(H=S/q\)。对全部整数 \(n\in[\theta H,2\theta H]\) 有
\[
 Q^\psi_{S,r}(n)=q^{-1}Q_S(n)+O(S^C e^{-2Mn}).                     \tag{7}
\]
这是 Mass (41) 的同证区间版。约分分母 \(2\le d\le q\) 时，两边 \(dn,S/d\) 都在 \([2n,S]\)，只须 \(4\theta<1\)。在 \(v=C_v\log S\le n/2\) 先给 \(F(v,y)\le C\) 于 \(2n\le y\le S\)，尾部上端 \(C e^{-(2n-v)g(y)}\le S^C e^{-2Mn}\)。普通前 \(J\) 份用 (4) 的有号和与平方和，得 Mass (40)，这里先增大 \(C_0\) 使 \(n\ge\theta C_0\log S\)。原空间 \(S\) 的斜表首簇偏差由 (34) 给 \(O(e^{-cS})\)。原斜表无时间缝与普通读数之差只需另一方向的普通尾，至多 \(C e^{-(S-v)g(n)}\)。减小 \(\theta\) 即可在 (7) 一并吸收这些误差。反演时从零余类也扣去前 \(J\) 份。

令 \(g^\psi(S)=d_{J+1}^\psi(S)\)。先把 \(q=2\) 的两类相加得全斜表余迹与普通余迹的比较。取 \(m=\min(g^\psi(S),g(S))\le M+O((\log S/S)^2)\)。以 \(e^{mn}\) 乘比较式，连续整数段上的误差为 \(S^C e^{-Mn}\)，两表节点至多一。在 \(N=\lceil\theta H\rceil\) 的加权和至多 \(S^C\)，由 \(F^\psi(v,S)\le F(v,S)\le C\) 延长即可。取 \(k=\lfloor\kappa H\rfloor\) 使 \(\kappa<\theta/2,\ \kappa\log7<M\theta/2\)。对 (5) 的双侧版本取 \(D=\lfloor c k^2/\log S\rfloor\)。两表在 \(N+D\) 的和相差 \(o(1)\)，最小偏差等于 \(m\) 的一表至少贡献一份，另一表因而非空且至多贡献 \(S^C e^{-D|g^\psi(S)-g(S)|}\)。故
\[
       |g^\psi(S)-g(S)|\le C(\log S/S)^2 .
\]
这给 (B) 的共同下端。

现在固定任意 \(q,r,j',\psi\)，仍取 \(H=S/q,\ N=\lceil\theta H\rceil,\ k=\lfloor\kappa H\rfloor\)。若 \(g^\psi_r<g(S)\)，上端已得。否则取 \(m=g(S)\)，以 \(e^{mn}\) 乘 (7)，两表节点仍至多一。对任意固定 \(A>0\)，只要 \(C_0\) 够大、\(c>0\) 够小，(5) 给
\[
 \left|e^{m n'}Q^\psi_{S,r}(n')-q^{-1}e^{m n'}Q_S(n')\right|
       \le S^{-A},\qquad N\le n'\le N+c k^2/\log S                 \tag{8}
\]
对整数 \(n'\) 成立。确实 \(7^k S^C e^{-M N}\le S^C e^{-M\theta H/2}\)，先用 \(H\ge C_0\log S\)，另一项只需 \(S^C e^{-\log S/c}\)。此处 \(C\) 与 \(q\) 及增大的 \(C_0\) 无关。普通表权和至少一，故取 \(A=3\)，再取区间末端，得
\[
   (2q)^{-1}\le S^C e^{-\lfloor c k^2/\log S\rfloor (g^\psi_r-g(S))}.
\]
由 \(H\ge C_0\log S\) 即得 (B)。任意固定 \(k_0\) 取 \(q=\max(2,k_0)\) 给不同副本，得第 \(J+k_0\) 份的结论。

**读回压强。** 取普通表和 \(j'=0\)。(8) 对所有余类都可用 \(m=g(S)\)，包括含有最小根的余类。取任意充分小的固定 \(\theta_0>0\)，\(n'=\lceil\theta_0 S\rceil\) 及 \(q=\lfloor c_5\sqrt{S/\log S}\rfloor\)。先固定 (8) 的常数，再取 \(c_5\) 足够小。此时 \(N=O(\sqrt{S\log S})\)，而 \(c k^2/\log S\ge2\theta_0 S\)，所以 (8) 适用。取含最小根的余类，左表加权和至少一。由 (A) 得
\[
 Q_S(n')\ge q(1-S^{-3})e^{-n' g(S)}
               \ge c\sqrt{S/\log S}\,e^{-M n'} .
\]
给定任意大实 \(s\)，取 \(S=s/\theta_0\)。因 \(g(S)>0\)，\(Q_S(s)\ge Q_S(\lceil s\rceil)\)。两向交换后 \(A_s(S)=Q_S(s)+A_S(s)-Q_s(S)\)，末两项由 (2) 和正间隔给 \(O(e^{-\eta S})\)，可先选 \(\theta_0 M<\eta/2\)。再用 \(A_s(S)\le2JS B(s)\) 便得到 (C)。

## 5　范围与有限核查

第 1–3 节的普通表结果不需要角色。缺少同史换基时，无缝的实迹不提供 (7) 的余类读数。另取 \(F(t,s)=2+3e^{-ts}\) 检验精确支和计数约定。它保留两向交换和重根，\(B=0\)，对角极限二，第三份偏差线性。若把二替成 \(3/2\)，对角极限就失去整数性。第 327 轮的单侧余类模型也没有本页要求的完整双向热表。

从本目录运行 `python3 -IB realcheck.py`。标准库只核有限代数与误差方向，不验证无限极限或原场前件。固定表正支未证明 \(b_\infty>0\)，也未证明一般重数下 \(e^{Ms/2}B(s)\) 有严格正极限。
