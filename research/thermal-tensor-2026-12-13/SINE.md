# 逐标签的奇张量与共同信息的统一一阶项

取 [CAPACITY (C1)](CAPACITY.md) 的有限正表 \(P\)，记标签概率为 \(\pi_i\)。
本节只用 \(B\) 实半正定及 \(0\le b_i=B_{ii}\le1/4\)。
一个条件独立表示是联合律 \(J,X,Y\)，左右 \(X=(i,x),Y=(j,y)\) 的边缘对为 \(P\)，
且给 \(J\) 后独立。令
\[
 C_W(P)=\inf I(J;X,Y),\quad I_0=I_P(X;Y)=\sum_{ij}\pi_i\pi_j d(B_{ij}),
 \quad T=\sum_i\pi_i b_i,\quad U=\sum_i\pi_i b_i^2 .
\]
\(d\) 如 [OVERLAP](OVERLAP.md)。\(C_W\) 是 Wyner 共同信息。
允许标记与标签相关，也允许两侧给定标记后的分布不同。
有
\[
 \boxed{\quad T-I_0\le C_W(P)\le T-I_0+4U.\quad}                  \tag{S4}
\]
由 \(B_{ij}^2\le b_i b_j\)，有 \(I_0\le T^2\)。
特别地 \(T(1-T)\le C_W\le 2T\)，且 \(\max b_i\to0\) 时
\(C_W=T(1+O(\max b_i))\)。常数与标签数和最小权无关。
(S4) 是对精确输出、条件独立的单份代价，不主张它等于 [OVERLAP (H1)](OVERLAP.md)
允许误差的代价。二态特例用该稿的 (H3)。

## 1　从负相关的一侧读所有对角

设 \(D(u)=u\log u-u+1\)，\(D(0)=1\)。任意 \(u,v\ge0\) 有
\[
       -(u-1)(v-1)\le D(u)+D(v).
\]
固定 \(u\) 后把右侧与左侧之差在 \(v=e^{1-u}\) 取最小，
剩 \(u\log u-2u+3-e^{1-u}\)。它在一处值和导数为零，
二阶导 \(1/u-e^{1-u}\ge0\)，零点用连续性。

令 \(S\) 为真实边缘积。给标记后两侧相对自身边缘的密度是
\(f_J(X),g_J(Y)\)，逐点标记平均均为一。
对任意耦合 \(\Gamma\) 具有同样两边缘，逐点积分上式给
\[
 \int (1-P/S)\,d\Gamma
       \le E_J[D_{\rm KL}(P_{X|J}\Vert P_X)+D_{\rm KL}(P_{Y|J}\Vert P_Y)]
       = I(J;X,Y)+I_0 .                                           \tag{S5}
\]
此处字母表有限。对连续空间，若用奇异耦合必须另付对角取值的正则性。
现在取 \(\Gamma\) 让两标签相同、两符号相反，左端正是 \(T\)。
这只是检验对偶量，真实数据的两标签仍独立。
更一般的有理表可在所有运输计划中最大化左端，保留一份可验证的下端。

## 2　光滑标量读数与两套张量腿

本节构造取到上端的具体生成器。与 [BRIDGE](BRIDGE.md) 的符号舍入类似，
先消去非线性函数的高次偏差。这里改用正弦读数，并让幅度依标签变化。
对非零行取单位向量 \(u_i\)，使
\(B_{ij}=\sqrt{b_i b_j}\,\langle u_i,u_j\rangle\)。记
\[
 s_i=2b_i,\quad d_i=\sqrt{e^{s_i} b_i/\sin s_i},\qquad
 c_k=\binom{2k}{k}/[4^k(2k+1)],\qquad
 v_i^\pm=\bigoplus_{k\ge0}(\pm1)^k
           \sqrt{ c_k(\sin s_i)^{2k+1}/s_i}\ u_i^{\otimes(2k+1)}.
\]
\(0<s_i\le1/2\)。由 \(\sin s_i\ge23s_i/24\)，\(e^{1/2}<5/3\)，
有 \(d_i^2\le20/23<1\)。
用 \(\arcsin\) 与 \(\operatorname{arsinh}\) 的幂级数得
\[
 \|v_i^\pm\|=1,\qquad
 \sqrt{s_i s_j}\langle v_i^+,v_j^-\rangle
 =\operatorname{arsinh}\big(\sqrt{\sin s_i\sin s_j}\langle u_i,u_j\rangle\big).
\]
只需在这两张有限表的张成空间取标准高斯 \(G\)。
给 \(G\)，左右各自按 \(\pi\) 抽标签，并独立输出符号，条件均值分别为
\(L_i=d_i\sin(\sqrt{s_i}\langle G,v_i^+\rangle)\) 和
\(R_j=d_j\sin(\sqrt{s_j}\langle G,v_j^-\rangle)\)。
零对角行直接输出公平币。高斯特征函数给
\[
 E L_i R_j=d_i d_j e^{-(s_i+s_j)/2}
       \sinh(\sqrt{s_i s_j}\langle v_i^+,v_j^-\rangle)=B_{ij}.
\]
因此只有一个高斯标记，维数至多两倍标签数。构造只需两端 Gram，
不必展开所有张量坐标。这里的高斯是辅助变量，对真实规范场的分布没有高斯假定。

对每一侧，
\[
 E L_i^2=b_i\frac{\sinh s_i}{\sin s_i}\le b_i(1+s_i^2/2),\qquad
 E L_i^4\le 3b_i^2 e^{2s_i}(s_i/\sin s_i)^2.
\]
第一式的上端可用
\(\sinh s-\sin s\le(s^3/3)/(1-1/13440)\) 与 \(\sin s\ge23s/24\)，
第二式用 \(|\sin x|\le |x|\)。
\(d(x)\le x^2/2+(\log2-1/2)x^4\) 由正级数。
两侧相加，与 \(b_i\) 的差不超过
\[
   b_i^2\left[\tfrac12+6(\log 2-\tfrac12)e(24/23)^2\right]<4 b_i^2 .
\]
最后用 \(\log2<.694,\ e<2.72\)。按 \(\pi\) 平均再减 \(I_0\)，即得 (S4)。
这个共同信息是输出携带的标记信息量，直接记录一个连续高斯样本的比特数
需要另算。若要求显式有限混合，(C5) 可用，因为每项对边缘积的比仍不超过四。

## 3　截断、严算和可被击穿的地方

若只用 \(0\le k<d\) 的张量腿，在两个互相垂直的新子空间中分别补齐单位长度。
异侧 \(\operatorname{arsinh}\) 的交错尾至多
\(c_d z^{2d+1}\)，\(z=\sqrt{\sin s_i\sin s_j}|\langle u_i,u_j\rangle|\le1/2\)。
原值与部分和都在 \([-z,z]\)，由中值定理与 \(\cosh(1/2)<2\)，
\[
    |\widetilde B_{ij}-B_{ij}|
          \le 2c_d\,|B_{ij}|\,z^{2d}
          \le 2c_d\,|B_{ij}|\,4^{-d}.                            \tag{S6}
\]
这里取 \(d\ge1\)，若 \(z=0\) 直接相等。
该界结合 (C7) 的真律分母即可给整个复制表的误差。
若把正负两套张量取成同号，异侧内积换成 \(\arcsin\)，
非零相关一般会错误增大。

[ticket.py](ticket.py) 读取有理 \(\pi,B\)，先用精确 Schur 消元验半正定，包括零枢轴。
程序给 (S4)、(H3)、(H5) 的有理包围及 (S6) 的保守截断。
(H3) 使用单标签或全表预定符号映射 \(x\mapsto s_i x\)，
\(q=s^\top\Pi B\Pi s\)。不超过十六个标签时在首号固定后穷举，
更长时自动使用全正与每个单标签，允许另给任意有限组符号。
选择基于精确输入。若传入统计估计，必须将事后选择及矩误差另行联合覆盖。
示例 [ticket-input.json](ticket-input.json) 是有理正表，包含一张零行，
全表符号正负不同。它不对应已匹配的四维 Wilson 应力。
