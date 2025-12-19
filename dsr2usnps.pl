#!/usr/bin/perl -w

use strict;

my $vcfFile = $ARGV[0];
my $tempFile = "$vcfFile.temp";

open(IF,$vcfFile) or die " ERROR: Unable to open VCF file $vcfFile\n\n";
open(OF,">$tempFile") or die;

my @snpsLines = ();

while(my $line = <IF>){
	
	if($line =~ /.+Cluster=(\d+).+/){
		
		push(@snpsLines,[$1,$line]);
	}
	else{
		print OF $line;
	}
}

close IF;

my @snpsLines_sorted = sort { $a->[0] <=> $b->[0] } @snpsLines;

my $maior = 1;
my $count = 1;
for(my $i=0;$i<=$#snpsLines_sorted;$i++){
	print OF $snpsLines_sorted[$i][1];
	if($i>0){
		if($snpsLines_sorted[$i][0] == $snpsLines_sorted[$i-1][0]){
			$count++;
			if($count > $maior){
				$maior = $count;
			}
		}
		else{
			$count = 1;
		}
	}
}

print " MAIOR CLUSTER = $maior SNPs\n";

close OF;

open(HA,">$vcfFile.haplo.fasta") or die;
open(DI,">$vcfFile.diplo.fasta") or die;

$vcfFile = $tempFile;

my $iREF;
my $iALT;
my $iInds;
my @IDs;

my @catSNPs = ();
for(my $i=0;$i<=$#IDs;$i++){
	$catSNPs[$i] = "";
}

my @catSNPsDiplo = ();
for(my $i=0;$i<=($#IDs*2+1);$i++){
	$catSNPsDiplo[$i] = "";
}

open(IF,$vcfFile) or die " ERROR: Unable to open VCF file $vcfFile\n\n";
my $lineN = 0;
while(my $line = <IF>){

	$lineN++;

	if($line =~ /^#CHROM/){
	
		chomp $line;
		
		my @splitLine = split(/\t/,$line);
		
		for(my $i=0;$i<=$#splitLine;$i++){
			$iREF = $i if($splitLine[$i] eq "REF");
			$iALT = $i if($splitLine[$i] eq "ALT");
			$iInds = $i+1 if($splitLine[$i] eq "FORMAT");
		}
		
		if($ARGV[1]){
			
			open(NOMES,$ARGV[1]) or die " ERROR: unable to open labels file $ARGV[1]\n\n";
			my @renomes = ();
			while(my $nome = <NOMES>){
				chomp $nome;
				push(@renomes,$nome);
			}
			my $nInds = $#splitLine - $iInds + 1;
			my $nLabels = scalar(@renomes);
			if($nLabels == $nInds){
				@IDs = @renomes;
			}
			else{
				die " ERROR: the number of labels in file $ARGV[1] ($nLabels) is not equal to the number of individuals in file $vcfFile ($nInds)\n\n";
			}
		}
		else{
			@IDs = @splitLine[$iInds..$#splitLine];
		}
	}
	elsif($line =~ /^SNP_higher_path/){
		chomp $line;
		my @splitLine = split(/\t/,$line);
		
		my $ref = $splitLine[$iREF];
		my $alt = $splitLine[$iALT];
		
		my @GTblocks = @splitLine[$iInds..$#splitLine];
		
		for(my $i=0;$i<=$#GTblocks;$i++){
			
			if($GTblocks[$i] =~ /([01\.])[\/\|]([01\.])/){
				
				if($1 eq "." or $2 eq "."){
					$catSNPs[$i] .= "?";
					
					$catSNPsDiplo[$i*2] .= "?";
					$catSNPsDiplo[$i*2+1] .= "?";
				}
				elsif($1 eq $2){
					if($1 eq "0"){
						$catSNPs[$i] .= $ref;
						
						$catSNPsDiplo[$i*2] .= $ref;
						$catSNPsDiplo[$i*2+1] .= $ref;
					}
					elsif($1 eq "1"){
						$catSNPs[$i] .= $alt;
						
						$catSNPsDiplo[$i*2] .= $alt;
						$catSNPsDiplo[$i*2+1] .= $alt;
					}
				}
				else{
					my $juntos = "$ref$alt";
					$catSNPs[$i] .= "M" if($juntos =~ /^[AC]{2}$/);
					$catSNPs[$i] .= "R" if($juntos =~ /^[AG]{2}$/);
					$catSNPs[$i] .= "W" if($juntos =~ /^[AT]{2}$/);
					$catSNPs[$i] .= "S" if($juntos =~ /^[CG]{2}$/);
					$catSNPs[$i] .= "Y" if($juntos =~ /^[CT]{2}$/);
					$catSNPs[$i] .= "K" if($juntos =~ /^[GT]{2}$/);
					
					$catSNPsDiplo[$i*2] .= $ref;
					$catSNPsDiplo[$i*2+1] .= $alt;
				}
			}
			else{
				die " ERROR: genotype not found for sample $IDs[$i] (line $lineN)\n\n";
			}
		}	
	}
}
close IF;
unlink($tempFile);

for(my $i=0;$i<=$#IDs;$i++){
	print HA ">$IDs[$i]\n$catSNPs[$i]\n";
	print DI ">$IDs[$i]\n$catSNPsDiplo[$i*2]\n>$IDs[$i]\n$catSNPsDiplo[$i*2+1]\n";
}

close HA;
close DI;

print "\n";
