"""Re-evaluate the worked example using a local copy of the documented model revision."""
import argparse
import json
from pathlib import Path

import torch
from transformers import AutoModelForCausalLM,AutoTokenizer

HERE=Path(__file__).resolve().parent


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('checkpoint',type=Path,help='Local directory containing revision 6212145e0131d3744171739ea5232afc6aaa7c76')
    args=parser.parse_args()
    token=AutoTokenizer.from_pretrained(args.checkpoint,local_files_only=True)
    model=AutoModelForCausalLM.from_pretrained(args.checkpoint,local_files_only=True,dtype=torch.bfloat16,
                                             device_map={'':'cuda:0'},use_kernels=False).eval()
    active=[]
    with torch.inference_mode():
        for stim in ('A','F'):
            prompt=(HERE/f'P226_IL17{stim}.txt').read_bytes().decode('utf-8')
            archived=json.loads((HERE/f'P226_IL17{stim}.json').read_bytes())
            expected=archived['treatment_score'][archived['genes'].index('IL6')]
            gene=token.encode('IL6',add_special_tokens=False)
            assert len(gene)==1
            prefix=token.encode(prompt,add_special_tokens=False)
            scores=[]
            for sign in '+-':
                suffix=token.encode(sign,add_special_tokens=False)
                assert token.encode(sign+'IL6',add_special_tokens=False)==suffix+gene
                ids=torch.tensor([prefix+suffix],device=model.device)
                logits=model(input_ids=ids,attention_mask=torch.ones_like(ids),use_cache=False,logits_to_keep=1).logits[0,-1].float()
                scores.append(float(logits[gene[0]]-logits.logsumexp(0)))
            active.append(scores[0]-scores[1])
            print(f'IL-17{stim} score {active[-1]:.5f} (archived {expected:.5f})')
    print(f'A minus F: {active[0]-active[1]:.5f}. Matched control cancels in this contrast.')


if __name__=='__main__':
    main()
