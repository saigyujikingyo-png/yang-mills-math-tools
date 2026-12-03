# 双倍圆的对角标签与长圆二元检验

[主控 face-library](../face-library/README.md) 的短圆式 (7) 和长圆式 (8) 经独立复核，两个方向成立。本轮新结果是将短圆条件改成同一张双倍圆表的对角增益，长圆允许丢掉总热权趋零的重端。两端可分别采用下面的方案。指定连续族仍缺实际的联合尺度界。

## 一　短圆只在双倍圆读两次

在 $2m$ 普通圆的两张相对片上用同一分组，记
$B_\alpha=\sum_a\sqrt{\Pr(\alpha(X)=\alpha(Y)=a)}$。$\alpha$ 为至多 r 个粗组，$\mathcal C$ 为校准细组。$\Gamma$ 是给定细组后各空间弦条件 log 比振幅上界的平方和。原短圆 m 的组均值预测误差满足

$$
 \boxed{1-\frac{B_\alpha}{B_{\mathcal C}}
      \le\eta_\alpha\le
       1-e^{-\Gamma/8}\left(\frac{B_\alpha}{B_{\mathcal C}}\right)^2.}
$$

左端适用于任何细化。右端对普通 Wilson 的逐弦箱有显式 $\Gamma$，随 $\beta N^{3/2}h\to0$ 消失，h 为单弦箱直径。没有额外的 r 倍。固定粗组时 $B_{\mathcal C}$ 递增到 $u_m^{-1/2}$。不想损失两倍时可把细表非对角元也计入，见 [PREFIX (5)](PREFIX.md)。

[对角证明与同组抽样](SHORT.md) · [真实前缀与末端](PREFIX.md) · [同一表的长圆谱逼近](COOL.md)

## 二　长圆可只看是否命中

长 N 圆真实相对片的漏判率为 e。独立取两条同一长圆各一张片，判为匹配的概率为 q。若 $e=o(1)$、$r q\le L^{b+o(1)}$，可替代原来的 $r u_N\le L^{b+o(1)}$。取 $\log r\le L^{\rho+o(1)}$，$0\le\rho<1$，短圆 $\eta_\alpha\le(1+\exp(amE_0))^{-1}$，$m\le N/4$。对固定二次幂 k 满足 $3k(1-\rho)>b$，沿原场分离矩、斜切和指定相传递得到 $\Delta\ge E_0/k$。有限格证明见 [LONG](LONG.md)。两种条件均为充分条件。

另一选择在 $am/P$ 有固定正下端时直接按同一 $2m$ 圆的粗表计算近似长圆热权。表逐项开方后，取**奇异值**的 $N/m$ 次方再归一。用已付的同一粗组预测误差控制谱误差。未先付误差时不能将其当作精确降温。

## 三　旧场复算与验收

$6^3,\beta=2.510363$ 的原 32 条链、3072 帧逐字节重放旧九列。新增三向绕圈符号和绝对值标签。八层普通圆上，粗细对角和分别为 1.866299、2.133355。四层纯度上端的代入由 .287103 降到 .219722，八个符号组的预测误差下端代入 .125181。整链删一范围 .117563 至 .132988。这些是回溯诊断，绝对值阈值用过旧二矩信息。没有总体区间、生产点通过结论或新链。实际 N 与 m 也不满足主线尺寸。固定格距另以 $\beta\le.60,N=4m,m\ge512$ 验证单组、格点 $E_0=.015$ 的输入。

[原场和校准](WILSON.md) · [整链结果](sample.json) · [近投影及稀有重态](report.json) · [外部来源](SOURCES.md) · [短圆卡](card.json) · [长圆卡](small-card.json)

## 复算

在项目根或独立包根运行。Python 3 与 NumPy，合订包完整复算还需 SciPy、mpmath，Lean 版本见包内工具链。`--replay` 用 g++ 在临时目录编译旧采样器并增加记录。默认检查只读，不写回原档。后两行为数值示例，输入须另有真实总体预算。

~~~sh
d=math_tools/handoffs/2026-12-03/face-matching
OPENBLAS_NUM_THREADS=1 python3 -B "$d/check.py" --full --lean
OPENBLAS_NUM_THREADS=1 python3 -B "$d/check.py" --replay --jobs 2
python3 -B "$d/matching.py" short 9.99 10 0.0001
python3 -B "$d/matching.py" long 0.001 0.00001 10000 100
~~~

179 项上游输入，新增 252 个有理前缀、440 个谱降温、48 个近分块核、2200 个二元阈值和 16 条 Lean 标量。数值核对为浮点交叉检查。Lean 标量不涵盖算子极限、Wilson 积分或真实统计误差。
