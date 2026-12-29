#pragma once 

#if ROOT_VERSION_CODE >= ROOT_VERSION(6, 00, 0)

#include <TH1.h>
#include <TH2.h>
#include <TCanvas.h>
#include <TLegend.h>
#include <TPad.h>
#include <TKey.h>
#include <TSystem.h>

#include <string>
#include <vector>
#include <format>
#include <ctime>
#include <map>
#include <algorithm>
#include <fstream>

#include "sPhenixStyle.h"
#include "sPhenixStyle.C"

#include "Special_colors.h"

std::array<Int_t, 8> sp_cls {};
Int_t x {0}, y {0};
UInt_t w = 0;
UInt_t h = 0;
std::string global_tag {"Er_09-dR_01"};
std::string global_name {};
std::ofstream Truth_single_data_output {};
std::ofstream Truth_pair_data_output {};
std::ofstream Cluster_pair_data_output {};
std::ofstream Cluster_single_data_output {};
std::string Er_val {""};
std::string dR_val {""};
void ProcessGlobalTag()
{
	std::size_t Er_pos 	= global_tag.find( "_" );
	std::size_t sep		= global_tag.find( "-" );
	std::size_t dR_pos 	= global_tag.rfind( "_" );
	Er_val 			= global_tag.substr( Er_pos + 2, sep - Er_pos - 2 );
	dR_val			= global_tag.substr( dR_pos + 2 );
	global_name = "E_{Cluster} / E_{Truth} = 0."+Er_val + " , #Delta R_{Truth, Cluster} = 0."+dR_val;
	return;	
}	
void ConfigureTLegend(TLegend* l, bool header=false)
{
	l->SetFillColor(0);
	l->SetFillStyle(0);
	l->SetBorderSize(0);
	l->SetTextSize(0.035f);
	if(header)
	{
		l->AddEntry("", "#bf{#it{sPHENIX}} Internal", "");
		l->AddEntry("", "Pythia8 p+p #sqrt{s} = 200 GeV","");

		time_t timestamp;
		time(&timestamp);
		l->AddEntry("", ctime(&timestamp), "");
		l->AddEntry("", global_name.c_str(), "");
	}
	return;
}

void MakeColorSet(Skaydis_colors* st)
{
	sp_cls[0]=TColor::GetColor(
			st->lesbian_Flag->at(0).at(0), 
			st->lesbian_Flag->at(0).at(1),
			st->lesbian_Flag->at(0).at(2)
		);
	sp_cls[1]=TColor::GetColor(
			st->lesbian_Flag->at(2).at(0), 
			st->lesbian_Flag->at(2).at(1),
			st->lesbian_Flag->at(2).at(2)
		);
	sp_cls[2]=TColor::GetColor(
			st->lesbian_Flag->at(3).at(0), 
			st->lesbian_Flag->at(3).at(1),
			st->lesbian_Flag->at(3).at(2)
		);
	sp_cls[3]=TColor::GetColor(
			st->lesbian_Flag->at(5).at(0), 
			st->lesbian_Flag->at(5).at(1),
			st->lesbian_Flag->at(5).at(2)
		);
	sp_cls[4]=TColor::GetFreeColorIndex();	
	new TColor(
			sp_cls[4],
			st->enby_Flag->at(0).at(0), 
			st->enby_Flag->at(0).at(1),
			st->enby_Flag->at(0).at(2)
		);
	sp_cls[5]=TColor::GetFreeColorIndex();
	new TColor(
			sp_cls[5],
			st->enby_Flag->at(1).at(0), 
			st->enby_Flag->at(1).at(1),
			st->enby_Flag->at(1).at(2)
		);
	sp_cls[6]=TColor::GetFreeColorIndex();
	new TColor(
			sp_cls[6],
			st->trans_Flag->at(0).at(0), 
			st->trans_Flag->at(0).at(1),
			st->trans_Flag->at(0).at(2)
		);
	sp_cls[7]=TColor::GetFreeColorIndex();
	new TColor(
			sp_cls[7],
			st->trans_Flag->at(1).at(0), 
			st->trans_Flag->at(1).at(1),
			st->trans_Flag->at(1).at(2)
		);
	return;
}

void MatchToAll(TH1F* Real, TH1F* All, std::string label, std::string var, std::ofstream data_file)
{
	if(!Real || !All) return;
	TCanvas* c1 	= new TCanvas(label.c_str(), label.c_str(), x, y, w, h);
	c1->cd();
	TPad* p1	= new TPad("p1", "p1", 0, 0, 1, 0.33);
	TPad* p2	= new TPad("p2", "p2", 0, 0.35, 1,1);
	p2->cd();

	int offset = 0; 
	if(label.find("Tr") != std::string::npos) offset=6;
	Real->SetLineColor(sp_cls[0+offset]);
	All->SetLineColor(sp_cls[(5+offset)%8]);
	Real->SetMarkerColor(sp_cls[0+offset]);
	All->SetMarkerColor(sp_cls[(5+offset)%8]);
	float mean = Real->GetMean()*0.5;
	if(mean <= 0 ) mean = 0.1;
      	Real->GetYaxis()->SetRangeUser(mean, All->GetMaximum()*1.25);
	All->Draw("e1");
	All->GetYaxis()->SetRangeUser(mean /*Real->GetMean()*0.5*/, All->GetMaximum()*1.25);
	Real->Draw("e1 same");

	if(var.find("d") == std::string::npos && (var.find("ta") != std::string::npos || var.find("hi") != std::string::npos))
			p2->SetLogx();
	p2->SetLogy();

	p1->cd();
	
	TH1F* ratio 	= (TH1F*) Real->Clone();
	ratio->Divide(All);
	ratio->SetLineColor(sp_cls[2]);
	ratio->SetMarkerColor(sp_cls[2]);
	ratio->Draw("e1");
	ratio->SetYTitle("Real / All ");
	if(var.find("d") == std::string::npos && (var.find("ta") != std::string::npos || var.find("hi") != std::string::npos))
		p1->SetLogx();
	p1->SetLogy();

	c1->cd();
	p1->Draw();
	p2->Draw();

	p2->cd();
	
	TLegend* l 	= new TLegend(0.2, 0.7, 0.35, 0.9);
	TLegend* l1	= new TLegend(0.2, 0.5, 0.35, 0.7);
	ConfigureTLegend(l, true);
	ConfigureTLegend(l1);
	std::string lb {label};	
	std::string second_label="Truth particle";
	
	if(label.find("Truth") != std::string::npos)
	{
		second_label="Cluster";
		lb += " Particles";
	}
	
	if(label.find("_pair") != std::string::npos)
	{
		if( label.find("luster") != std::string::npos) lb="Cluster Pairs";
		else lb = "Truth Pairs";
	}
	
	l->AddEntry("", Form("%s E_{T}", lb.c_str()), "");
	l->Draw();
	l1->AddEntry(Real, Form("'Real' %s (Matched to at least one %s)", lb.c_str(), second_label.c_str()));
	l1->AddEntry(All, Form("All %s (passing Kinematic cuts)", lb.c_str()));
	l1->AddEntry(ratio, Form("Real / All %s", lb.c_str()));
	l1->AddEntry("", "", "");
	float integral_rat = (float) Real->Integral() / (float) All->Integral();
	if(var.find("E_{T") != std::string::npos)
	{
		data_file<<"\n" <<Er_val<<","<<dR_val<<",All, All,"<<(float)Real->Integral() <<","<<(float)All->Integral()<<","<<integral_rat;
	}	
	else
	{
		data_file<<","<<(float)Real->Integral<<","<<(float)All->Integral<<","<<integral_rat;
	}
	l1->AddEntry("", std::format("#int Real / #int All = {:.3e}", integral_rat).c_str(), "");
	l1->Draw();
	
	c1->cd();
	c1->Print(Form("~/%s_%s_%s_funct.pdf", global_tag.c_str(), label.c_str(), var.c_str()));
	delete c1;
	return;

}
void CompareSingles(TFile* raw_results)
{
	if(!raw_results) return;

	TH1F* RealClusters 	= (TH1F*) raw_results->Get("h_RealCluster");
	TH1F* AllClusters 	= (TH1F*) raw_results->Get("h_AllCluster");
	TH1F* MatchTruth 	= (TH1F*) raw_results->Get("h_MatchedTruth");
	TH1F* AllTruth 		= (TH1F*) raw_results->Get("h_AllTruth");
	if(RealClusters && AllClusters) MatchToAll(RealClusters, AllClusters, "Clusters", "ET", Cluster_single_data_output);
	if(MatchTruth && AllTruth) MatchToAll(MatchTruth, AllTruth, "Truth", "ET", Truth_single_data_output);
	
	//Eta
	TH1F* RealClusters_Eta	= (TH1F*) raw_results->Get("h_Eta_Real_Clusters");
	TH1F* AllClusters_Eta	= (TH1F*) raw_results->Get("h_Eta_All_Clusters");
	TH1F* MatchTruth_Eta	= (TH1F*) raw_results->Get("h_Eta_Matched_Truth");
	TH1F* AllTruth_Eta	= (TH1F*) raw_results->Get("h_Eta_All_Truth");
	if(RealClusters_Eta && AllClusters_Eta) MatchToAll(RealClusters_Eta, AllClusters_Eta, "Clusters", "Eta", Cluster_single_data_output);
	if(MatchTruth && AllTruth) MatchToAll(MatchTruth_Eta, AllTruth_Eta, "Truth", "Eta", Truth_single_data_output);
	
	//Phi
	TH1F* RealClusters_Phi	= (TH1F*) raw_results->Get("h_Phi_Real_Clusters");
	TH1F* AllClusters_Phi	= (TH1F*) raw_results->Get("h_Phi_All_Clusters");
	TH1F* MatchTruth_Phi	= (TH1F*) raw_results->Get("h_Phi_Matched_Truth");
	TH1F* AllTruth_Phi	= (TH1F*) raw_results->Get("h_Phi_All_Truth");
	if(RealClusters && AllClusters) MatchToAll(RealClusters_Phi, AllClusters_Phi, "Clusters", "Phi", Cluster_single_data_output);
	if(MatchTruth && AllTruth) MatchToAll(MatchTruth_Phi, AllTruth_Phi, "Truth", "Phi", Truth_single_data_output);
	
	return;
}

void ComparePairs(TFile* raw_results)
{
	if(!raw_results) return;
	TH1F* RealClusterPairs	= (TH1F*) raw_results->Get("h_ClusterPairET");
	TH1F* AllClusterPairs	= (TH1F*) raw_results->Get("h_ClusterPairETAll");
	TH1F* MatchTruthPairs	= (TH1F*) raw_results->Get("h_TruthPairET");
	TH1F* AllTruthPairs	= (TH1F*) raw_results->Get("h_TruthPairETAll");
	if(RealClusterPairs && AllClusterPairs) MatchToAll(RealClusterPairs, AllClusterPairs, "Cluster_pair", "ET", Cluster_pair_data_output);
	if(MatchTruthPairs && AllTruthPairs) MatchToAll(MatchTruthPairs, AllTruthPairs, "Truth_pair", "ET", Truth_pair_data_output);

	//dEta
	TH1F* RealClusterPairs_dEta	= (TH1F*) raw_results->Get("h_dEta_Real_Clusters");
	TH1F* AllClusterPairs_dEta	= (TH1F*) raw_results->Get("h_dEta_All_Clusters");
	TH1F* MatchTruthPairs_dEta	= (TH1F*) raw_results->Get("h_dEta_Matched_Truth");
	TH1F* AllTruthPairs_dEta	= (TH1F*) raw_results->Get("h_dEta_All_Truth");
	if(RealClusterPairs_dEta && AllClusterPairs_dEta) MatchToAll(RealClusterPairs_dEta, AllClusterPairs_dEta, "Cluster_pair", "dEta", Cluster_pair_data_output);
	if(MatchTruthPairs_dEta && AllTruthPairs_dEta) MatchToAll(MatchTruthPairs_dEta, AllTruthPairs_dEta, "Truth_pair", "dEta", Truth_pair_data_output);
	
	//dPhi
	TH1F* RealClusterPairs_dPhi	= (TH1F*) raw_results->Get("h_dPhi_Real_Clusters");
	TH1F* AllClusterPairs_dPhi	= (TH1F*) raw_results->Get("h_dPhi_All_Clusters");
	TH1F* MatchTruthPairs_dPhi	= (TH1F*) raw_results->Get("h_dPhi_Matched_Truth");
	TH1F* AllTruthPairs_dPhi	= (TH1F*) raw_results->Get("h_dPhi_All_Truth");
	if(RealClusterPairs_dPhi && AllClusterPairs_dPhi) MatchToAll(RealClusterPairs_dPhi, AllClusterPairs_dPhi, "Cluster_pair", "dPhi", Cluster_pair_data_output);
	if(MatchTruthPairs_dPhi && AllTruthPairs_dPhi) MatchToAll(MatchTruthPairs_dPhi, AllTruthPairs_dPhi, "Truth_pair", "dPhi", Truth_pair_data_output);
	
	//dR
	TH1F* RealClusterPairs_dR	= (TH1F*) raw_results->Get("h_dR_Real_Clusters");
	TH1F* AllClusterPairs_dR	= (TH1F*) raw_results->Get("h_dR_All_Clusters");
	TH1F* MatchTruthPairs_dR	= (TH1F*) raw_results->Get("h_dR_Matched_Truth");
	TH1F* AllTruthPairs_dR	= (TH1F*) raw_results->Get("h_dR_All_Truth");
	if(RealClusterPairs_dR && AllClusterPairs_dR) MatchToAll(RealClusterPairs_dR, AllClusterPairs_dR, "Cluster_pair", "dR", Cluster_pair_data_output);
	if(MatchTruthPairs_dR && AllTruthPairs_dR) MatchToAll(MatchTruthPairs_dR, AllTruthPairs_dR, "Truth_pair", "dR", Truth_pair_data_output);
	
	//EEC
	TH1F* RealClusterPairs_EEC	= (TH1F*) raw_results->Get("h_EEC_Real_Clusters");
	TH1F* AllClusterPairs_EEC	= (TH1F*) raw_results->Get("h_EEC_All_Clusters");
	TH1F* MatchTruthPairs_EEC	= (TH1F*) raw_results->Get("h_EEC_Matched_Truth");
	TH1F* AllTruthPairs_EEC	= (TH1F*) raw_results->Get("h_EEC_All_Truth");
	if(RealClusterPairs_EEC && AllClusterPairs_EEC) MatchToAll(RealClusterPairs_EEC, AllClusterPairs_EEC, "Cluster_pair", "EEC", Cluster_pair_data_output);
	if(MatchTruthPairs_EEC && AllTruthPairs_EEC) MatchToAll(MatchTruthPairs_EEC, AllTruthPairs_EEC, "Truth_pair", "EEC", Truth_pair_data_output);
	
	return;	
}

std::string DropUnderscore(std::string name)
{
	std::string label = name;
	std::replace(label.begin(), label.end(), '_', ' ');
	return label;
}

void findPairedHistos(std::vector<TH1F*> Real, std::vector<TH1F*> All, std::vector<std::array<std::pair<TH1F*, TH1F*>, 6>*>* hists, bool isSingle)
{
	std::vector<int> index {};
	if(isSingle)
	{
		for(int i=0; i<3; i++){
			hists->push_back(new std::array<std::pair<TH1F*, TH1F*>, 6>);
			index.push_back(0);
		}
	}
	else
	{
		for(int i=0; i<5; i++){
			hists->push_back(new std::array<std::pair<TH1F*, TH1F*>, 6>);
			index.push_back(0);
		}
	}
	
	for(int i= 0; i<(int) Real.size(); i++)
	{
		//grab the name for the histogram and find the matching tags
		std::string real_name = Real.at(i)->GetName();
		std::string xname = Real.at(i)->GetXaxis()->GetTitle();
		std::string tag_second {};
		tag_second = real_name.substr(real_name.rfind("_")+1);
		for(int j=0; j<(int) All.size(); j++)
		{
			int var=-1;
			std::string all_name = All.at(j)->GetName();
			std::string all_second = all_name.substr(all_name.rfind("_")+1);
			if(all_second == tag_second)
			{

				//catching which variable is being plotted////////
				//						//
				//	Which varaible  Index  Singles		//
				//	E_{T}		0 	True		//
				//	E_{T, i} 	0	False		//
				//	#eta 		1 	True		//
				//	#delta #eta	1	False		//	
				//	#varphi 		2	True		//
				//	#delta #varphi 	2	False		//
				//	R		3	False		//
				//	R_{L}		4	False		//
				//////////////////////////////////////////////////
				if(!isSingle)
				{
					if( xname.find("E_{T, i}") != std::string::npos )
						var = 0;
					else if( xname.find("#Delta #eta") != std::string::npos ) 
						var = 1;
					else if( xname.find("#Delta #varphi") != std::string::npos ) 
						var = 2;
					else if( xname.find("R_{L}") != std::string::npos )
						var = 4;
					else if( xname.find("R") != std::string::npos )
						var = 3;
					else
						var = -1;
				}
				else
				{
					if( xname.find("Delta") != std::string::npos ) 
						var = -1;
					else if( xname.find("E_{T}") != std::string::npos )
						var = 0;
					else if ( xname.find("#eta") != std::string::npos )
						var = 1;
					else if ( xname.find("#varphi") != std::string::npos )
						var = 2;
					else 
						var = -1;
				}

				if(var == -1) continue;
//				std::cout<<"Variable int: " <<var <<" Variable: "<<xname <<", Index: " <<index[var]<<std::endl;
				if(index[var] >= 6) //continue;
					std::cout<<"Variable int: " <<var <<" Variable: "<<xname <<", Index: " <<index[var]<<std::endl;
				hists->at(var)->at(index[var])=std::make_pair(Real.at(i), All.at(j));
				index[var]++;
				break;
			}
		}
	}
	return;
}
void DrawBinComps(TCanvas* c, int canvas_numb, std::pair<TH1F*, TH1F*> hists, std::pair<std::string, std::string> bins)
{
	if(!c || c == nullptr ) return;
	c->cd();
	TPad* p = nullptr;
        if(canvas_numb!=-1) p = (TPad*)(c->cd(canvas_numb));
	TH1F* Real = hists.first;
	TH1F* All = hists.second;
	if( !Real || !All) return;
	int offset=0;
	bool isTruth { ((std::string)Real->GetName()).find("Tr") != std::string::npos };
	if(isTruth) offset=6;
	Real->SetLineColor(sp_cls[0+offset]);
	All->SetLineColor(sp_cls[(5+offset)%8]);
	Real->SetMarkerColor(sp_cls[0+offset]);
	All->SetMarkerColor(sp_cls[(5+offset)%8]);	
	All->Draw("e1");
	float mean = Real->GetMean()*0.5;
	if(mean <= 0 ) mean = 0.1;
      	Real->GetYaxis()->SetRangeUser(mean, All->GetMaximum()*1.25);
	All->GetYaxis()->SetRangeUser(mean, All->GetMaximum()*1.25);
	Real->Draw("e1 same");
	bool isLogx = true;
	std::string xvar = Real->GetXaxis()->GetTitle();
	if(xvar.find("eta") != std::string::npos || xvar.find("phi") != std::string::npos) isLogx = false;
	if(xvar.find("Delta") != std::string::npos) isLogx = true;
	if(canvas_numb != -1)
	{
		if(isLogx)p->SetLogx();
		p->SetLogy();
	}
	else
	{
		if(isLogx)c->SetLogx();
		c->SetLogy();
	}
	float all_int = All->Integral();
	float real_int = Real->Integral();
	real_int = real_int / all_int;
	TLegend* l1 = new TLegend(0.75, 0.7, 0.9, 0.9);
	ConfigureTLegend(l1);
	bool isSingle = true;
	if(xvar.find("Delta") != std::string::npos || xvar.find("E_{T, i}")!= std::string::npos) isSingle = false;
	if(canvas_numb == -1)
	{
		if(isTruth)
		{
			l1->AddEntry(Real, "Matched Truth Particle");
			l1->AddEntry(All, "All Truth Particles in acceptance region");
		}
		else
		{
			l1->AddEntry(Real, "Real Topoclusters");
			l1->AddEntry(All, "All Topoclusters in acceptance region");
		}
	}
	l1->AddEntry("", std::format("#int Matched / #int All = {:.3e}", real_int).c_str(), "");
	if(xvar.find("E_{T") != std::string::npos && canvas_numb == -1 )
	{
		if(isTruth )
		{
			if(isSingle)
				Truth_single_data_output<<Er_val<<","<<dR_val<<"," <<bin.first<<","<<bin.second<<","<<(float)Real->Integral() <<","<<(float)All->Integral()<<","<<real_int<<std::endl;
			else
				Truth_pair_data_output<<Er_val<<","<<dR_val<<"," <<bin.first<<","<<bin.second<<","<<(float)Real->Integral() <<","<<(float)All->Integral()<<","<<real_int<<std::endl;
		}
		else
		{
			if(isSingle)
				Cluster_single_data_output<<Er_val<<","<<dR_val<<"," <<bin.first<<","<<bin.second<<","<<(float)Real->Integral() <<","<<(float)All->Integral()<<","<<real_int<<std::endl;
			else
				Cluster_pair_data_output<<Er_val<<","<<dR_val<<"," <<bin.first<<","<<bin.second<<","<<(float)Real->Integral() <<","<<(float)All->Integral()<<","<<real_int<<std::endl;
		}
	}
	l1->SetTextSize(0.03f);
	l1->Draw();
	c->cd();
	if( canvas_numb != -1 ) p->Draw();
	return;
}
void SingleizeBinned(std::array<std::array<std::pair<TH1F*, TH1F*>, 6>, 6> histos, std::array<std::array<std::pair<std::string, std::string>, 6>, 6> bins, std::string var_tag, std::string filename)
{
	for(int i=0; i<(int)histos.size(); i++)
	{
		for(int j=0; j<(int)histos.at(i).size(); j++)
		{
			if(!histos[i][j].first) continue;

			TCanvas* c1 = new TCanvas();
			DrawBinComps(c1, -1, histos[i][j], bins[i][j]);
			TLegend* l1 = new TLegend(0.1, 0.2, 0.4, 0.6);
			ConfigureTLegend(l1, true); 
			l1->SetTextSize(0.03f);
			l1->AddEntry("", DropUnderscore(var_tag).c_str(), "");
			l1->AddEntry("", Form("Lead Jet: %s", bins[i][j].first.c_str()), "");
			l1->AddEntry("", Form("Sublead Jet: %s", bins[i][j].second.c_str()), "");
			l1->Draw();
			c1->Print(filename.c_str());
		}
	}
	return;	
		
}
void DrawBinned(std::vector<TCanvas*> c, std::array<std::vector<std::array<std::pair<TH1F*, TH1F*>, 6>*>, 6> histos, std::string var_tag)
{
	std::array<std::string, 6> bin_label {};
	std::array<std::string, 6> subbin_label {}; 
	std::array<std::array<std::pair<std::string, std::string>, 6>,6> all_label {};
	std::vector<std::array<std::array<std::pair<TH1F*, TH1F*>, 6>, 6>*> histos_var {};
	std::vector<std::string> var_names {};
	for(int i=0; i<(int)histos[0].size(); i++)
		histos_var.push_back(new std::array<std::array<std::pair<TH1F*, TH1F*>, 6>, 6>{});
	for(int i = 0; i<(int)histos.size(); i++)
	{
		for(int j=0; j<(int)histos.at(i).size(); j++)
		{
			if(i==0)
			{
				if(j==0) var_names.push_back("Et");
				if(j==1 && (histos_var.size() > 3)) var_names.push_back("dPhi"); 
				else if(j==1 ) var_names.push_back("Phi"); 
				if(j==2 && (histos_var.size() > 3)) var_names.push_back("dEta"); 
				else if(j==2 ) var_names.push_back("Eta"); 
				if(j==3) var_names.push_back("R");
				if(j==4) var_names.push_back("EEC");
			}
			for(int k=0; k<(int)histos[i][j]->size(); k++)
			{
				if(!histos[i][j]->at(k).first) continue;
				else{
					std::string hTitle = histos[i][j]->at(k).first->GetTitle();
					std::size_t first_comma = hTitle.find(",");
					std::size_t second_comma = hTitle.find(",", first_comma+1);
					second_comma = hTitle.find(",", second_comma+1);
					std::string tag_second = hTitle.substr(second_comma+1);
					if(subbin_label[j].find("p") == std::string::npos)
						subbin_label[j]=tag_second;
					std::string tag_first = hTitle.substr(first_comma+1, second_comma - first_comma -1 );
					if(bin_label[i].find("p") == std::string::npos) 
						bin_label[i]=tag_first;
					all_label[i][j]=std::make_pair(tag_first, tag_second);
					histos_var[j]->at(i)[k]=histos[i][j]->at(k);
				
				}
			}
			
		}
	}
	c[0]->cd();
	c[0]->cd(1);
	TLegend* l1= new TLegend(0,0,1,1);
	ConfigureTLegend(l1, true);
	l1->SetTextSize(0.08f);
	l1->AddEntry("", DropUnderscore(var_tag).c_str(), "");
	l1->Draw();
	c[0]->cd();
	for(int j=0; j<(int)c.size(); j++){
		for(int i = 2; i<(int)bin_label.size() + 2; i++)
		{
			c[j]->cd(i);
			TLegend* l = new TLegend(0,0,1,1);
			ConfigureTLegend(l);
			l->SetTextSize(0.1f);
			l->AddEntry("", bin_label[i-2].c_str(), "");
			l->Draw();
		}
	}
	c[0]->cd();
	for(int k=0; k<(int)c.size(); k++)
	{
		for(int i = 0; i<(int)subbin_label.size(); i++)
		{
			int j = 1+(i+1)*7;
			c[k]->cd(j);
			TLegend* l = new TLegend(0,0,1,1);
			ConfigureTLegend(l);
			l->SetTextSize(0.1f);
			l->AddEntry("", subbin_label[i].c_str(), "");
			l->Draw();
		}
	}
	c[0]->cd();
	for(int i=0; i<(int)histos.size(); i++)
	{
		for(int k=0; k<(int)histos[i].size(); k++)
		{
			for(int j=0; j<(int)histos[i][k]->size(); j++)
			{
				int canvas_column = i+2;
				int canvas_row = j+1;
				int canvas_number = canvas_row*7 + canvas_column;
				if(var_tag.find("Single") != std::string::npos && k > 2 ) continue;
				DrawBinComps(c[k], canvas_number, histos[i][k]->at(j));
			}
		}
	}
	std::cout<<__LINE__<<std::endl;
	for(int i=0; i<(int)c.size(); i++)
	{
		std::string fname = "~/"+global_tag+"_"+var_tag+"_"+var_names[i]+"_binned.pdf";
		c[i]->Print(Form("~/%s_%s_%s_binned.pdf[", global_tag.c_str(), var_tag.c_str(), var_names[i].c_str()));
		c[i]->Print(fname.c_str());
		std::cout<<__LINE__<<" instance " <<i <<std::endl;
		SingleizeBinned(*(histos_var[i]), all_label, var_tag, fname);
		c[i]->Print(Form("~/%s_%s_%s_binned.pdf]", global_tag.c_str(), var_tag.c_str(), var_names[i].c_str()));
	}
	return;
}
void CompareLeadBin(TFile* raw_results)
{
	std::array<TDirectory*, 6> dirs {};
	if(!raw_results) return;
	for(int i=0; i<(int)dirs.size(); i++)
	{
		TDirectory* dir = raw_results->GetDirectory(Form("jet_dep/lead_bin_%d", i));
		if(!dir){
			dirs.at(i)=nullptr;
		       	continue;
		}
		dirs.at(i)=dir;
	}
	std::array<std::vector<std::array<std::pair<TH1F*, TH1F*>, 6>*>, 6> cluster_histograms 		{}; 
	std::array<std::vector<std::array<std::pair<TH1F*, TH1F*>, 6>*>, 6> truth_histograms 		{}; 
	std::array<std::vector<std::array<std::pair<TH1F*, TH1F*>, 6>*>, 6> cluster_pair_histograms 	{}; 
	std::array<std::vector<std::array<std::pair<TH1F*, TH1F*>, 6>*>, 6> truth_pair_histograms 	{}; 
	std::array<std::vector<std::string>, 6> keys {};
	int j=0;
	for(int i=0; i<(int)dirs.size(); i++)
	{
		std::vector<std::string> dir_key {};
		if(!dirs.at(i)){
			keys.at(i)=dir_key;
			continue;
		}
		TIter next_key(dirs.at(i)->GetListOfKeys());
		TKey* key {nullptr};
		std::vector<TH1F*> SingleClusterReal 	{};
		std::vector<TH1F*> SingleClusterAll  	{};
		std::vector<TH1F*> SingleTruthMatch  	{};
		std::vector<TH1F*> SingleTruthAll	{};
		std::vector<TH1F*> PairClusterReal 	{};
		std::vector<TH1F*> PairClusterAll  	{};
		std::vector<TH1F*> PairTruthMatch  	{};
		std::vector<TH1F*> PairTruthAll		{};

		while( (key=(TKey*)(next_key())))
		{
			std::string keyN = key->GetName();
			TH1F* h = (TH1F*)(dirs.at(i)->Get(keyN.c_str()));
			if(!h) continue;
			if(keyN.find("Pair") == std::string::npos && keyN.find("d") == std::string::npos && keyN.find("EEC") == std::string::npos )
			{
				//this collects all the singles
				if(keyN.find("Cl") != std::string::npos)
				{
					if(keyN.find("All") != std::string::npos) SingleClusterAll.push_back(h);
					else SingleClusterReal.push_back(h);
				}
				else
				{
					if(keyN.find("All") != std::string::npos) SingleTruthAll.push_back(h);
					else{
					       	SingleTruthMatch.push_back(h);
					}
				}
			}
			else
			{
				if(keyN.find("Cl") != std::string::npos)
				{
					if(keyN.find("All") != std::string::npos) PairClusterAll.push_back(h);
					else PairClusterReal.push_back(h);
				}
				else
				{
					if(keyN.find("All") != std::string::npos) PairTruthAll.push_back(h);
					else PairTruthMatch.push_back(h);
				}
			}
		}
		std::vector<std::array<std::pair<TH1F*, TH1F*>,6>*> cls {};
		std::vector<std::array<std::pair<TH1F*, TH1F*>,6>*> ts 	{};
		std::vector<std::array<std::pair<TH1F*, TH1F*>,6>*> clp	{};
		std::vector<std::array<std::pair<TH1F*, TH1F*>,6>*> tp	{};
		findPairedHistos(SingleClusterReal, SingleClusterAll, &cls, true);
		findPairedHistos(SingleTruthMatch, SingleTruthAll, &ts, true);
		findPairedHistos(PairClusterReal, PairClusterAll, &clp, false);
		findPairedHistos(PairTruthMatch, PairTruthAll, &tp, false);
		cluster_histograms.at(i)=cls;
		truth_histograms.at(i)=ts;
		cluster_pair_histograms.at(i)=clp;
		truth_pair_histograms.at(i)=tp;

	}
	std::vector<TCanvas*> truth_canvas{};
	std::vector<TCanvas*> cluster_canvas{};
	std::vector<TCanvas*> truth_pair_canvas{};
	std::vector<TCanvas*> cluster_pair_canvas{};
	for(int i=0; i<(int)truth_histograms[0].size(); i++)
		truth_canvas.push_back(new TCanvas(Form("Bin_Truth_Singles_%d", i), Form("Bin Truth Singles %d", i), 0, 0, w, h));
	for(int i=0; i<(int)truth_histograms[0].size(); i++)
		cluster_canvas.push_back(new TCanvas(Form("Bin_Clusters_Singles_%d", i), Form("Bin Cluster Singles %d",i), 0, 0, w, h));
	for(int i=0; i<(int)truth_histograms[0].size(); i++)
		truth_pair_canvas.push_back( new TCanvas(Form("Bin_Truth_Pair_%d", i), Form("Bin Truth Pair %d", i), 0, 0, w, h));
	for(int i=0; i<(int)truth_histograms[0].size(); i++)
		cluster_pair_canvas.push_back(new TCanvas(Form("Bin_Clusters_Pair_%d", i), Form("Bin Cluster Pair %d", i), 0, 0, w, h));

	for(int i=0; i<(int)truth_canvas.size(); i++) 
		truth_canvas[i]->Divide(7, 7, 0.005, 0.005);
	for(int i=0; i<(int)cluster_canvas.size(); i++)
		cluster_canvas[i]->Divide(7, 7, 0.005, 0.005);
	for(int i=0; i<(int)truth_pair_canvas.size(); i++)
		truth_pair_canvas[i]->Divide(7, 7, 0.005, 0.005);
	for(int i=0; i<(int)cluster_pair_canvas.size(); i++)
		cluster_pair_canvas[i]->Divide(7, 7, 0.005, 0.005);
	DrawBinned(truth_canvas, truth_histograms, "Single_Truth");
	std::cout<<__LINE__<<std::endl;
	DrawBinned(cluster_canvas, cluster_histograms, "Single_Cluster");
	std::cout<<__LINE__<<std::endl;
	//DrawBinned(truth_pair_canvas, truth_pair_histograms, "Pair_Truth");
	//DrawBinned(cluster_pair_canvas, cluster_pair_histograms, "Pair_Cluster");

	return;
}

void DrawResults(TFile* raw_results, std::string tag = "Er_09-dR_01")
{
	SetsPhenixStyle();
	global_tag = tag;
	ProcessGlobalTag();
	Skaydis_colors* st = new Skaydis_colors();
	gStyle->SetPalette(100, st->Lesbian_log_gradient_PT);
	gVirtualX->GetWindowSize(gClient->GetRoot()->GetId(), x, y, w, h);
	w=1900;
	h=1150; //set to my monitor as this stopped acting correctly for some reason--I think I'm having computer issues :/
	MakeColorSet(st);

	Truth_single_data_output.open("../tabulated/Parameter_Sweep_Results_Truth_single.csv"); 
	Truth_pair_data_output.open("../tabulated/Parameter_Sweep_Results_Truth_pair.csv"); 
	Cluster_single_data_output.open("../tabulated/Parameter_Sweep_Results_Cluster_single.csv"); 
	Cluster_pair_data_output.open("../tabulated/Parameter_Sweep_Results_Cluster_pair.csv"); 

	CompareSingles(raw_results);
	ComparePairs(raw_results);
	//CompareLeadBin(raw_results);
	Truth_single_data_output.close();
	Truth_pair_data_output.close();
	Cluster_single_data_output.close();
	Cluster_pair_data_output.close();
	return;
}
#endif
