#!/usr/bin/perl -w
#
# Author: Ruan Jue
#
use strict;

my $total = 0;
my @nums = ();

my $len = 0;
while(<>){
	if(/^>/){
		push(@nums, $len),$total+=$len if($len);
		$len = 0;
	} else {
		$len += length($_) - 1;
	}
}
push(@nums, $len),$total+=$len if($len);

my $n_seq = @nums;
my $avg = sprintf("%0.2f", $total / $n_seq);

print "Total:	$total\n";
print "Count:	$n_seq\n";
print "Average:	$avg\n";

my @nxxs = ();
my @l = (0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9,1,1.1,1.2,1.3,1.4,1.5,1.6,1.7,1.8,1.9,2,2.1,2.2,2.3,2.4,2.5,2.6,2.7,2.8,2.9,3,3.1,3.2,3.3,3.4,3.5,3.6,3.7,3.8,3.9,4,4.1,4.2,4.3,4.4,4.5,4.6,4.7,4.8,4.9,5,5.1,5.2,5.3,5.4,5.5,5.6,5.7,5.8,5.9,6,6.1,6.2,6.3,6.4,6.5,6.6,6.7,6.8,6.9,7,7.1,7.2,7.3,7.4,7.5,7.6,7.7,7.8,7.9,8,8.1,8.2,8.3,8.4,8.5,8.6,8.7,8.8,8.9,9,9.1,9.2,9.3,9.4,9.5,9.6,9.7,9.8,9.9,10);
my $n;
foreach $n (@l){
	push(@nxxs, int($total*$n*0.1));
}

push(@nxxs, $total + 1);

my $i = 0;
my $j = 0;

@nums = sort {$b <=> $a} @nums;

my $median = $nums[int($n_seq / 2)];

print "Median:	$median\n";

$len = 0;

for(;$i<@nums;$i++){
	$len += $nums[$i];
	while($nxxs[$j] <= $len){
		print "N".($j).":	$nums[$i]\t". ($i + 1) . "\n";
		$j ++;
	}
}

1;
