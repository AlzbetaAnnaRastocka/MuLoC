import numpy as np
import pandas as pd
import pytest
from muloc.muloc_core.beam import _search, run_beam_muloc
from muloc.muloc_core.bootstrapping import run_bootstrapping, bootstrap_accessions
from muloc.muloc_core.samples_status import initialize_samples_status
from muloc.config import validate_muloc


def reference(matrix, phenotype, width, max_loci, penalty):
    # Literal simulation algorithm, intentionally storing all extensions on tiny inputs.
    positive,negative=phenotype==1,phenotype==0
    empty=((),np.zeros(len(phenotype),dtype=bool),0.,())
    beam,best=[empty],empty
    for _ in range(max_loci):
        extensions=[];seen=set()
        for indices,prediction,score,path in beam:
            for i in range(matrix.shape[1]):
                if i in indices:continue
                combination=tuple(sorted(indices+(i,)))
                if combination in seen:continue
                seen.add(combination)
                pred=prediction | matrix[:,i]
                value=pred[positive].sum()/positive.sum()-penalty*pred[negative].sum()/negative.sum()
                extensions.append((combination,pred,value,path+(i,)))
        if not extensions:break
        beam=sorted(extensions,key=lambda s:s[2],reverse=True)[:width]
        if beam[0][2]>best[2]:best=beam[0]
    return best


@pytest.mark.parametrize('width',[1,3,10])
@pytest.mark.parametrize('penalty',[0,1,2.4])
@pytest.mark.parametrize('batch_size',[1,7,1000])
def test_exact_simulation_equivalence(width,penalty,batch_size):
    for seed in range(5):
        rng=np.random.default_rng(seed)
        matrix=rng.random((16,12))<.3
        # Duplicate columns create ties and repeated-generation paths.
        matrix[:,9]=matrix[:,0]
        phenotype=np.array([0]*8+[1]*8)
        a=_search(matrix,phenotype,width,4,penalty,batch_size)
        b=reference(matrix,phenotype,width,4,penalty)
        assert a[0]==b[0] and a[2]==b[2] and a[3]==b[3]
        np.testing.assert_array_equal(a[1],b[1])


def inputs(matrix,phenotype):
    x=pd.DataFrame(matrix,dtype=bool,columns=[f'Chr01_{i}' for i in range(len(matrix[0]))],index=[f's{i}' for i in range(len(matrix))])
    status=initialize_samples_status(pd.DataFrame({'Taxa':x.index,'trait':phenotype}),x)
    info=pd.DataFrame({'position_key':x.columns,'#CHROM':1,'POS':range(x.shape[1])})
    return x,status,info


def test_reports_follow_winning_path_and_score():
    x,status,info=inputs([[0,0,0],[0,0,0],[1,1,0],[1,1,0],[1,0,1],[0,0,1]],[0,0,1,1,1,1])
    selected,final=run_beam_muloc(x,status,info,max_loci=3)
    assert selected.combination_score.iloc[-1]==1
    assert selected.new_class1_resolved.sum()==4
    assert selected.new_class0_spoiled.sum()==0
    assert final.status_name.eq('resolved_class1').sum()==4
    assert status.status_name.eq('unresolved_class1').sum()==4
    assert selected.position_key.is_unique


def test_empty_best_retains_output_schema_and_initial_status():
    x,status,info=inputs([[1],[1],[0],[0]],[0,0,1,1])
    selected,final=run_beam_muloc(x,status,info)
    assert selected.empty and 'position_key' in selected and 'combination_score' in selected
    pd.testing.assert_frame_equal(status,final)


def test_no_greedy_stopping_inside_beam():
    x,status,info=inputs([[1,1],[0,0],[1,0],[0,1]],[0,0,1,1])
    selected,final=run_beam_muloc(x,status,info,max_loci=2)
    assert len(selected)==2
    assert selected.net_gain.iloc[0]==0
    assert selected.combination_score.iloc[-1]==.5


def test_beam_avoids_greedy_trap():
    from muloc.muloc_core.greedy import run_greedy_muloc
    x=np.zeros((10,3),dtype=bool)
    x[0,0]=True; x[4:9,0]=True
    x[4:7,1]=True;x[7:10,2]=True
    matrix,status,info=inputs(x,[0]*4+[1]*6)
    greedy,_=run_greedy_muloc(matrix,status,info,max_loci=3)
    selected,_=run_beam_muloc(matrix,status,info,max_loci=3)
    assert greedy.position_key.iloc[0]=='Chr01_0'
    assert selected.position_key.tolist()==['Chr01_1','Chr01_2']
    assert selected.combination_score.iloc[-1]==1


def test_bootstrap_uses_beam_and_repeated_draws(monkeypatch):
    import muloc.muloc_core.search as dispatch
    x,status,info=inputs([[0,0],[0,0],[1,0],[0,1]],[0,0,1,1])
    original=dispatch.run_beam_muloc;calls=[]
    def checked(*args,**kwargs):
        calls.append((args[0].copy(),kwargs.copy()))
        return original(*args,**kwargs)
    monkeypatch.setattr(dispatch,'run_beam_muloc',checked)
    result=run_bootstrapping(x,status,info,replicates=3,seed=42,beam_width=10)
    assert len(calls)==3 and all(k['beam_width']==10 for _,k in calls)
    first,_=bootstrap_accessions(x,status,seed=42)
    pd.testing.assert_frame_equal(calls[0][0],first)
    assert all(r['selected_positions'].combination_score.iloc[-1]==1 for r in result)
    again=run_bootstrapping(x,status,info,replicates=3,seed=42)
    for a,b in zip(result,again):pd.testing.assert_frame_equal(a['selected_positions'],b['selected_positions'])


@pytest.mark.parametrize('settings',[{'beam_width':0},{'search_method':'unknown'},{'search_method':'beam','min_new_class1_resolved':2}])
def test_config_rejects_invalid_search_settings(settings):
    errors=[];validate_muloc(dict(max_loci=4,min_avr_acc=50,**settings),errors)
    assert errors


def test_exact_ties_across_real_batch_boundary():
    rng=np.random.default_rng(16)
    x=rng.random((8,1007))<.2
    x[:,1000:1007]=x[:,:7]
    y=np.array([0]*4+[1]*4)
    expected=reference(x,y,10,3,1)
    actual=_search(x,y,10,3,1,batch_size=1000)
    assert actual[0]==expected[0] and actual[2]==expected[2] and actual[3]==expected[3]
