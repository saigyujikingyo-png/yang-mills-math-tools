# 第 117 轮　普通热圆上的热容极值与粗带检验

本轮是有条件的归约与有限复算。沿十月 Wilson 同一群、表示、历史和原相接口，先固定有限物理前缀，在原外盒内沿原提取加细，再送外盒极限。使用完整 Gauss 正谱、共同体积减法、原来的轴变换与联合平移。没有验证四维低温上端，未得无条件正质量隙。

## 1　普通短圆能检出的极值

以 \(u_n=2^nu_0\) 为单位，空间取 \((4,8,32)\)。写 \(K(t)=\sum e^{-tw_i}\)，能量从首根起算。\(p_i=e^{-w_i}/K(1)\)，热秩 \(X=1/\sum p_i^2\)，\(L=\log X\)。对径片联合概率的逐点平方根当作核，其奇异值平方给这些 \(p_i\)。每份重数保留。记
\[
 J_n=\tfrac12\log(K(1)K(32))-\log K(33/2),\quad
 E_n=X_nJ_n,\quad V_n=X_n\sum_i p_i(X_np_i-1)^2 .
\]

* [WT1](math_tools/handoffs/2026-12-15/physical-weighted117/README.md) 只需本层的费用，即有
\[
 |X_{n+1}-X_n|+E_{n+1}\le C E_n(1+E_n)^{15}.
\]
  从间隔有界的任一无穷列可传到全部后尾。WT2、WT12 只向实际跨过的纪录区间收费，允许其他层有大费用。该部分仍依赖 [#115](math_tools/handoffs/2026-12-15/physical-scaling115/CLOSE.md) 所引的带标记聚点谱引理。
* [T1–T14](math_tools/handoffs/2026-12-15/physical-heat117/TRANSITION.md) 给一个以两张短圆端片为起点的检验。假设 \(E_n\) 在纪录附近有界，见 T10。若热秩无界，则每次通过高区间 \([M,2M]\) 时，有至少 \(cM\) 个不同的层同时出现三个极值。热容 \(t^2(\log K)''(t)\) 达到 \((1/4+o(1))L^2\)，时长 \(t(1\pm1/L),t\) 的对数凸差趋于 \(\log\cosh(1/2)\)，最近复温零点的相对虚部为 \((\pi+o(1))/L\)。这里 \(t\ge2\)，可由 \(X^t\sum p_i^t=2X\) 定位。只用三实点的排除式为 T12。再有 \(\liminf J_n=0\)，即可送回 [BRIDGE](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md)。
* [A22–A30](math_tools/handoffs/2026-12-15/physical-action117/README.md) 与 [T15–T16](math_tools/handoffs/2026-12-15/physical-heat117/TRANSITION.md) 把普通费用和极值检验移到一只原圆上两条真粗带，只读 \(u_n^{3+o(1)}\) 根粗边，仍需完整联合律及辅助互信息上端。只要低次矩传得足够准，查峰时可在粗表上重新选中心。

## 2　中性读数与整数动量

[A1](math_tools/handoffs/2026-12-15/physical-action117/README.md) 只需间隔有界的层列上中性两时长热迹差有界，即可推出普通全迹有界。还有差趋零子列时有严格初值。对 \(SU(2)\) 可在普通无扭曲 Wilson 热圆上用中心平均读数。A11 用有界的长圆来源后验代替高次热概率。紧圆群三色对照仍有正的后验信号，避免把相邻层的信息读成缺口证据。

[CB1–CB53](math_tools/handoffs/2026-12-15/physical-checkboost117/README.md) 只取所有固定整数层移上首压强趋零的剩余聚点及非空质量测度。逐行使用三个整数标记的重数整除，零旁观行必非空。加入该稿所列高温输入可得原始质量测度和逐整数极限的密度下端。有关全尾压强趋零和无严格初值同时成立的部分是反证中的限制。对照模型满足多条实轴关系，仍未通过固定时间的换轴检验。

## 3　复算范围

~~~sh
for part in heat weighted action checkboost
do
  python3 -I -B "math_tools/handoffs/2026-12-15/physical-${part}117/check.py" || exit 1
done
~~~

发行包根另有统一的离线入口。脚本验证有限热谱、形状不等式、有限群、分箱扰动、消去与动量公式的实例。复温解析、共同历史和指定相内的传递保留为纸面证明与显式输入。未开新生产链，未修改旧的统计事件。
