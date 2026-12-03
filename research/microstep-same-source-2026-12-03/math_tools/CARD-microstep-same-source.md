# 固定剪切的微步同分母检验

取 \(T=P^{4d},\ w=(1-T)v,\ z_n=(1-\Pi_w)T^n v\)。两盒原 288 层链所缺 \(W_{15},W_{16},W_{19},W_{20}\) 已在相同 1,536 帧补齐，旧 31 列逐帧相同。19 个纯时间矩仍容许单谱点，三种空间试词给固定 \(z\) 色的微步相对下端仍为零。两种具有真正非零分母的独立自旋模型都通过这些纯时间矩，重标完整桥份额约为 \(3.10\,10^{-11}\) 和 \(0.6862914963\)。[推导与复算](../scalar/shear_microstep_same_source.md)

独立确认使用 \(4^3,6^3\) 各 32 条全新冷热链，每链 128 帧，同一原剪切与 \(U=R-17M/16\)。联合 95% 整链工作事件给出源的单步谱方差下端 \(7.8148\,10^{-6},4.4644\,10^{-6}\)，足以排除两盒各自的单谱点。确认方案在生成新链前于本地冻结。可选均值下端 \(W_1>W_0/64\) 两盒均未通过。[冻结设计](../scalar/shear_microstep_confirm_design.json)

归一 \(T^nv\) 与 \(w\) 的夹角余弦逐阶非增。一次谱方差证明每个 \(\|z_n\|^2>0\)，且 \(\|P^d z_n\|^2/\|z_n\|^2\) 在两盒各有与阶数无关的正下端。原作用的六色 Haar 比较和立方对称将这一点传给同一物理源、同一组端片的固定 \(x\) 向奇偶色。该颜色的响应介于六色平均的 \(1/2\) 与 \(3/2\)，对每个传播阶和立方盒成立。由此得到固定两盒全阶的重标下端 \(10^{-1170},10^{-3903}\)。这里使用的原作用比较随空间体积指数下降。

有限 \(d\) 的普适方差范数上端为 \(4d e^{-d\,\mathrm{arsinh}(1/d)}/(\sqrt{1+d^2}+d)\)。改用一阶多项式端点预测，在 \(d=64\) 时相对最佳加性预测的重标损失小于 \(2.931\,10^{-9}\)。四维理论的指定真空需要同一物理步上、细化及扩盒一致的空间参与下界。[资料侧尺度补记](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/bc5e56ff8f45a1b912a021d418d30f3a907dcae9/research/math_tools/handoffs/2026-12-03/microstep-review/README.md)

    python3 -B -m scalar.shear_microstep_same_source exact
    python3 -B -m scalar.shear_microstep_same_source archive
    python3 -B -m scalar.shear_microstep_same_source confirm

三个入口只读。按冻结种子重建两档用 generate 与 confirm-generate，可指定输出位置。资料侧固定 ZIP 已从其匿名原始端点读回，SHA-256 为 ef9091cd41917e123096c6c7cdc9e8c09c030aea5f5c56aebfd8b3684a891135。
