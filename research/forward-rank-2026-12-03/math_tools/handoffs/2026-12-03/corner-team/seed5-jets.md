# 同时分离点词在正时间半空间中稠密

2026 年 12 月 3 日。以下是从十月构造固定提交 [3456e5e](https://github.com/yang-mills-group/OpenAI-YM-20261028/tree/3456e5e75cf8d4cd558955a5c7638fba2d68f464) 推出的纸面引理。结论只涉及连续极限中点词所生成的空间。有限格上证明下述低窗消失仍是另一项任务。

## 1　每个词长只需一个布局

固定任意支撑相 \(\xi\)，令 \(V_\xi(q;v)\) 是 OS 正半空间的点词向量。位置 \(q=(q_1,\ldots,q_n)\) 满足
\[
 \mathcal O_n=\{q\in(\mathbb R^4)^n:\ q_j^0>0,\ q_i\ne q_j\ (i\ne j)\}.
\]
各槽标签 \(v_j\) 任取原构造的全部分级商场。每个标签可以选回一枚同级原始代表。保留一个固定的正时间 \(\tau>0\)。对每个 \(n\) 任选一组互异的三维空间点 \(x^{(n)}_j\)，例如 \(j e_1/(n+1)\)，记 \(q_n^*=((\tau,x^{(n)}_j))_j\)。

**结论。** 空词和全部 \(V_\xi(q_n^*;v)\) 的复线性包在该相的 OS 空间稠密。尤其若有界算子 \(B\) 杀掉空词和这些词，就有 \(B=0\)。取 \(B=\mathbf1_{(0,\mu)}(H_\xi)\) 时空词自动满足条件。固定每级商场的一组基并只取基标签也够，理由是逐槽多线性。这里需要任意词长和任意有限级，证明不要求对级数、词长或点距统一的估计。

另一种充分输入是全体同时间、空间互异的布局，并在各槽检测任意混合法向导数。这种表述无需在格上同时放入所有空间微分。若原检验已遍及所有分级标签，连额外的法向差分极限也可以省去。

## 2　上游保证的对象

* [正时间词与反射](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Words.lean#L56-L85>)只要求词内部位置互异、各时间严格为正。任意两词在反射拼接后位置仍互异，允许同侧若干点同时间。[Schwinger 的定义](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/OS/Schwinger.lean#L79-L83>)和 [Gram 的 dense 与 measure](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Hilbert/Kolmogorov.lean#L34-L38>)给出内积和全体正时间词的稠密性。[每相的等价与满射](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Extension.lean#L51-L80>)将此空间和物理空间相接。
* [相证书](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L136-L148>)逐相给出层级、公用商核、正交协变和同一套微分。由[商场读数](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Lift.lean#L56-L72>)以及[逐槽微分](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Differential.lean#L118-L130>)，在任意互异配置上有
\[
 \partial_{q_j^\alpha} S_\xi(q;v)
   =S_\xi(q;v_1,\ldots,D_\alpha v_j,\ldots,v_n),\qquad
 D_\alpha:\mathcal F_d\longrightarrow\mathcal F_{d+1}.
\]
  等式适用于完整配置的任一槽。标签和其提升后的原始代表可以在选相以前固定。共同商核使每个相都读出同一标签。
* [每相的 Almanac](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/EveryPhase/Pack.lean#L108-L132>)带有 [Compatible](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/BOUNDARY/Stage.lean#L190-L198>)。取该相已有的场核及其星操作，[可见性](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Org/Theatre.lean#L44-L50>)给出全管域函数。上游在[逐相提取这组见证](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/BOUNDARY/Derivative.lean#L338-L346>)中直接演示了这一取法。[全管域解析性](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Shift/Sol.lean#L118-L124>)、[有序实配置进入管域内部](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/C20.lean#L145-L155>)、[Wick 写入为实线性](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Work/C20.lean#L93-L101>)和 [emit_root 的逐点等式](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Next/BOUNDARY/Derivative.lean#L88-L101>)合起来给严格有序欧氏配置上的实解析性。这里用的是管域内的函数值。

## 3　同时间点附近如何取得实解析性

给定任意有限个互异的欧氏点 \(y_i\)。选单位向量 \(e\) 避开所有与 \(y_i-y_j\) 正交的大圆，再选一个固定正交矩阵 \(R\) 以 \(e\) 为时间行。于是 \(Ry_i\) 各时间互异，在原配置的某邻域内保持同一严格顺序。用[对所有互异配置成立的商场协变](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Euclid/Stress.lean#L44-L48>)同时旋转点与标签，再用层级的排列对称性固定排序，就把整个邻域的矩写为第 2 节中的有序管域读数。标签变换和排列在该邻域都固定。故每个有限阶欧氏矩在互异配置上局部实解析。

把这个论证用于 \(\Theta q\) 和 \(q'\) 的全部点。正外缓冲保证两侧互异。由反射内积公式，
\[
 K(q,q')=\langle V_\xi(q;v),V_\xi(q';v)\rangle
\]
在 \(\mathcal O_n\times\mathcal O_n\) 上联合实解析。旋转只作用在这个标量矩上，既不用在 OS 空间上旋转反射面，也不用让低能投影与欧氏旋转可交换。

## 4　由双变量内积推出范数 Taylor 展开

沿任一留在 \(\mathcal O_n\) 的直线段写 \(q(u)=q_0+u b\)，缩写 \(V(u)=V_\xi(q(u);v)\)，\(K(u,w)=\langle V(u),V(w)\rangle\)。以标签上的线性组合
\[
 \mathcal D_b=\sum_{j,\alpha} b_{j\alpha}D_{j,\alpha}
\]
逐次操作原词，得到按线性延拓解释的有限词和 \(V_m(u)=V_\xi(q(u);\mathcal D_b^m v)\)，其中 \(V_0=V\)。在第二个变量使用逐槽微分。交换两词并取复共轭后，对第一个变量同样处理。所有斜率都是实数，故
\[
 \partial_u^m\partial_w^l K(u,w)=\langle V_m(u),V_l(w)\rangle.
\]
这样反射时法向的负号已经由共轭交换纳入，毋须把提升后的标签误当作未经反射的左槽。

在任意中心 \(u_0\)，联合实解析给出某 \(R>0\) 和 \(M<\infty\)，使双变量 Taylor 系数绝对值至多 \(M R^{-m-l}\)。特别地
\[
 \left\|V_m(u_0)/m!\right\|^2\le M R^{-2m}.
\]
于是 \(W(h)=\sum_m h^m V_m(u_0)/m!\) 在 \(|h|<R\) 范数绝对收敛。双变量 Taylor 级数给出
\[
 \langle W(h),W(h)\rangle
 =\langle W(h),V(u_0+h)\rangle
 =K(u_0+h,u_0+h)
\]
对充分小的实 \(h\) 成立。中项先按第一个变量展开，再用第二个变量的收敛级数即可。展开范数平方便有 \(W(h)=V(u_0+h)\)。这里只使用已知的标量实解析和逐槽恒等式，没有预设向量可微、时间零场存在或频带截断后内部时间自动解析。

若 \(B\) 在某位置杀掉全部标签词，它也杀掉沿任一斜率的所有 \(V_m\)。由上式与实解析唯一性，\(BV(u)=0\) 沿整条可行线段成立。对每个固定标签分别应用，线段终点便再次拥有全体标签的结论。各标签的收敛半径可以不同。

正时间半空间去掉有限点后折线连通。先选一组与起点和终点均不相撞的临时位置，每次只移动一个点，避开其余有限个点。再由临时布局移至终点。这样连接了 \(\mathcal O_n\) 内任意两个布局。从 \(q_n^*\) 出发逐段传播即得全体点词。取闭包正交补投影即可证明第 1 节的稠密性。

若仅掌握全体互异空间布局上的混合法向导数，则保持空间点不动，从同一 \(\tau\) 沿直线改变各自的正时间。线段内碰撞不可能发生。余下空间重合而四维互异的布局由空间微扰及 Gram 连续性得到。只沿所有槽共同平移一个时间变量的导数不能替代这一步所用的任意混合导数。

## 5　混合矩与每个支撑相的低窗

对一个被检验的固定原词 \(w\)，写
\[
 c_\xi(s)=\langle w_\xi,e^{-sH_\xi}w_\xi\rangle,\qquad s\ge0 .
\]
这仍是互异点的反射拼接矩，包括 \(s=0\)。[相空间的紧性、满支撑、弱连续与整词读数](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L65-L101>)和[重心等式](<https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Phase/Mixture.lean#L113-L117>)给 \(c_\xi(s)\) 随相连续，积分后等于混合矩。固定 \(s_0>0\)，取 \(z=e^{-s_0 E}\)。对任意连续 \(g\ge0\) 紧支撑于 \((e^{-s_0\mu},1)\)，先对 \(z\) 的多项式使用上述结论，再由 \(\sup_\xi c_\xi(0)<\infty\) 作一致逼近。于是
\[
 \xi\longmapsto \langle w_\xi,g(e^{-s_0H_\xi})w_\xi\rangle
\]
连续、非负，平均等于相应的混合读数。混合测度在 \(0<E<\mu\) 为零时，该函数在每个相上都为零。取一列紧支撑函数穷尽开窗，得到每个相的低窗投影杀掉该词。整套论证逐词成立，无需在不可数族上交几乎处处事件。结合第 1 节便得到该相整个生成空间的开窗消失。

固定正缓冲、整词共同时间差以及含正时间分量的整词平移差都可保留。它们在联合谱上分别给出 \(e^{-hE}\)、\(1-e^{-hE}\) 或 \(1-e^{-hE+i p\cdot y}\)，当 \(h>0,E>0\) 时模严格为正。逐个紧子窗即可剥去。若不同槽各自带一个差分，需另外说明这些被检词的闭包。若只有纯空间差分，还须另行处理其零集。以上论证不把它们自动约掉。

## 6　使用边界

先在原格与原混合日程中，对每个固定的有限级代表保留正外缓冲，取得真空反射读数。再在连续矩中处理内部同时间或其微分。第 3 节在空间互异时保证这一步位于解析域内部。不能据此推断有限格差商对格距一致有界，亦不能在点重合时忽略接触项。只测固定级截断的一小组场，或只有随词长趋零的开窗，均未满足第 1 节的全局结论。
