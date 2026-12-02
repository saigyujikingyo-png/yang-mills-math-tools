# 工具卡 · 从原 Wilson 剪切中点和热纯度定位真空谱权

**输入。** 固定周期 \(4^3\) 空间、普通 \(SU(2)\) 物理迹、\(\beta_t=2.299188\)，沿用同一格步定义的去迹对角剪切 \(B\)。慢窗指 \(W_1\) 权中的跃迁比 \(x\in[5/9,1]\)。时间真空的 \(t_j=\lambda_j/\lambda_0\) 另按 Ward 权 \(t^v(1-t)^2|\langle j|B|\Omega\rangle|^2\) 归一。

| 主控分工 | 本轮可调用的结果 | 继续攻的量 |
|---|---|---|
| 剪切中点 | 各向同性的 24 条新链给 \(H_6=W_6-q_6(5/9)W_1/64\) 的单侧 98% 工作上端 \(-9.90064\,10^{-6}\)。原作用经消边给严格误差预算 \(1.037\,10^{-11}\)。 | 证明 \(\int Q_{12}(\widetilde H+e_H)\le0\)，即可严格得到窗权 \(\le1/64\)。|
| 普通纯度 | 严格的最优短圆引理 \(u_{24}\ge1-(1-u_8)^3/(3u_8-1)^2\)（\(u_8>1/2\)）。两个独立试验分别给 \(u_{24}\) 的工作下端 0.8716718 和 0.8417469。| 证明 \(\mathcal Z_{16}\ge(65/121)R_8^2\mathcal Z_8^2\)，或控制原物理迹的中低能激发总权。|
| 同源倍距 | 合并短圆、中点和 24/48 圆的差分后，在联合工作事件上，\(v=1\) 时 \(t<5/9\) 的真空份额 \(>0.93409\)，\(s=1,2,4\) 的归一倍距重叠分别 \(>0.0165649,\,0.00097249,\,3.0115\,10^{-7}\)。 | 从 Wilson 作用控制最高可见剪切带的源权或每层活跃带份额，让同一个物理源在扩盒、格距趋零后仍有统一长距预算。|

**严格参照。** 对整个 \(0\le\beta_s\le1/200\) 区间，慢窗权 \(<0.001259\)，\(1-u_{24}<1.032\,10^{-18}\)，裸源与固定 Ward 差分源的全部 \(s>0\) 重叠 \(>0.53359\)。生产点取 \(\beta_s=\beta_t\)。两种耦合均在有限空间。已构造固定 \(B\)、固定谱及真空的旋转族，显示两个有限圆目标独自容许指定远尺度的重叠指数小。[证明、统计范围及反向对照](../scalar/midpoint_purity_closure.md) · [各向同性待求积分](../scalar/midpoint_purity_haar.md)

**复算。** 以下命令在工具包根目录运行。四组原统计端点均保留向外取整或完整浮点报告。两次缝合估计都有标签无全程往返，直接批的原双侧区间穿过 1。联合预算依赖平衡采样及整链误差模型。Lean 核验六项有理代数引理。

~~~sh
python3 -B -m scalar.midpoint_purity_transfer
python3 -B -m scalar.midpoint_purity_haar
python3 -B -m scalar.midpoint_purity_seam
python3 -B -m scalar.midpoint_purity_seam --direct
python3 -B -m scalar.midpoint_purity_joint
python3 -B -m scalar.isotropic_purity_doubling
lean -DwarningAsError=true math_tools/frontier_2026/MidpointPurity.lean
~~~

要从原种子重放，可在三个相应命令后分别添加 `--replay-to` 和一个新的目录，再逐字节核对原始文件。[8→16 的 16 梯](frontier_2026/midpoint-purity-ladders.zip) · [24→48 的 16 梯](frontier_2026/purity-direct-ladders.zip) · [中点 24 条链](frontier_2026/midpoint-source.npz)
