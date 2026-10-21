
# TCR Project - Decision Log
Date: 2026-10-19

## Current setup
- OpenCode: v2.0.18
- Provider: OpenAI
- Model: openai/gpt-6.1-sol
- Agent: tcr-scientist
- Technical step budget: 80
- Agent shell: denied pending isolated execution
- Permissions: tested separately with guardrail-test

## Scientific decisions
- Initial dataset: AIRR-ML-25, train_dataset_1
- Initial subset: 100 repertoires (50 positive, 50 negative)
- Input sequence field: junction_aa
- V/J annotations excluded
- Experiment 0.1: controlled Cycle 1 reproduction
- Experiment 0.2: autonomous discovery, max 5 scientific cycles
- No prescribed analysis methods in Experiment 0.2

## Open issues
- Verify institutional permission for OpenCode integration
- Clarify DTU RDM and external model data usage
- Implement container isolation
- Implement externally verifiable experiment logging
- Reconstruct and verify local dataset subset
- Prepare independent holdout, baselines and controls
```
